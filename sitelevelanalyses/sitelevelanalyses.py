#!/usr/bin/env python3
"""
sitelevelanalyses.py

"""

from __future__ import annotations

import argparse, os, re, glob, io, math, warnings
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple
from collections import Counter

import numpy as np
import pandas as pd

from scipy.stats import wilcoxon, spearmanr, pearsonr
from statsmodels.stats.multitest import multipletests

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


# -------------------------
# Paths and constants
# -------------------------
RAW_DIR   = Path("consensuseachUMI/filtered")
OUT_DIR   = Path("consensuseachUMI/filteredcodoncounts")
QC_DIR    = Path("qc_outputs")
FIG_DIR   = Path("figures")
SUPP_DIR  = Path("supplementary")

SITE_FULL_MIN, SITE_FULL_MAX = 1, 122       # full span of raw codon count files
OUTPUT_SITE_MIN, OUTPUT_SITE_MAX = 12, 115  # mutagenized region retained in outputs
MUT_SITE_MIN,   MUT_SITE_MAX    = 12, 115
# Background estimated from BOTH unmutagenized flanks (5' sites 1-11, 3' sites 116-122)
UNMUT_SITES_FOR_BG = (
    list(range(SITE_FULL_MIN, MUT_SITE_MIN)) +
    list(range(MUT_SITE_MAX + 1, SITE_FULL_MAX + 1))
)
USE_WT_CENTERING = True
PSEUDOCOUNT = 0.5
WT_MIN_FREQ = 0.005
DEPTH_TH_FOR_CONSISTENCY = 100
MIN_UNIQUE_VARIANTS_FOR_STATS = 5

# Fallback colors
GREEN  = (0.133, 0.533, 0.200)
PURPLE = (0.660, 0.200, 0.460)

# -------------------------
# Helpers
# -------------------------
def _sample_basename(path: str) -> str:
    return os.path.basename(path).replace("_codoncounts.csv", "")

def _is_expected_sample_name(name: str) -> bool:
    return isinstance(name, str) and re.fullmatch(r"(pre|post)(LAI|1203)R\d+", name) is not None

def _gather_files(raw_dir: Path) -> Dict[str, List[str]]:
    paths = sorted(glob.glob(str(raw_dir / "*_codoncounts.csv")))
    pre, post = [], []
    for p in paths:
        name = _sample_basename(p)
        if not _is_expected_sample_name(name):
            continue
        (pre if name.startswith("pre") else post).append(p)
    return {"pre": pre, "post": post}

def _homolog_from_name(name: str) -> str:
    if "LAI" in name: return "LAI"
    if "1203" in name: return "1203"
    raise ValueError(f"Cannot infer homolog from sample name: {name}")

def _load_variants_with_wt(csv_path: Path) -> Dict[int, set]:
    df = pd.read_csv(csv_path)
    required = {"site","variant","wildtype"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{csv_path} missing columns: {missing}")
    out: Dict[int, set] = {}
    for site, g in df.groupby("site"):
        s = set(g["variant"].dropna().astype(str))
        wt = g["wildtype"].dropna().astype(str)
        if not wt.empty:
            s.add(wt.iloc[0])
        out[int(site)] = s
    return out

def _compute_mean_non_wt_count(df_bg: pd.DataFrame, codon_cols: list) -> float:
    """Mean count of non-WT, non-zero codons at unmutagenized sites.
    Matches calculate_background_threshold() in the updated notebook:
    zeros are excluded from both numerator and denominator."""
    codon_arr = np.array(codon_cols)
    counts = df_bg[codon_cols].values.astype(float)
    for i, wt in enumerate(df_bg["wildtype"].values):
        wt_idx = np.where(codon_arr == wt)[0]
        if wt_idx.size > 0:
            counts[i, wt_idx[0]] = np.nan
    non_wt_nonzero = counts[(counts > 0) & ~np.isnan(counts)]
    return float(non_wt_nonzero.mean()) if len(non_wt_nonzero) > 0 else 0.0

def _melt_and_flag_one(path: str, threshold: float, variants_dict: Dict[int,set]) -> pd.DataFrame:
    """Melt a codon counts file and flag each codon with is_wt, is_designed, passed_threshold.
    Used for cross-replicate consensus filtering in the merged PRE step."""
    df = pd.read_csv(path)
    codon_cols = [c for c in df.columns if c not in ("site","wildtype")]
    df[codon_cols] = df[codon_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    df = df[(df["site"] >= OUTPUT_SITE_MIN) & (df["site"] <= OUTPUT_SITE_MAX)].copy()

    long_df = df.melt(id_vars=["site","wildtype"], value_vars=codon_cols,
                      var_name="codon", value_name="counts")
    long_df = long_df.astype({"site": int, "codon": str, "wildtype": str, "counts": float})
    long_df["is_wt"] = long_df["codon"] == long_df["wildtype"]
    long_df["is_designed"] = [
        codon in variants_dict.get(site, set())
        for codon, site in zip(long_df["codon"], long_df["site"])
    ]
    long_df["passed_threshold"] = (long_df["counts"] > float(threshold)).astype(int)
    return long_df[["site","wildtype","codon","counts","is_wt","is_designed","passed_threshold"]]

def _melt_and_filter_one(path: str, threshold: float, variants_dict: Dict[int,set]) -> pd.DataFrame:
    """Melt and immediately zero out codons failing all retention criteria (WT, designed, above threshold).
    Used for per-replicate POST and PRE outputs."""
    long_df = _melt_and_flag_one(path, threshold, variants_dict)
    keep = long_df["is_wt"] | long_df["is_designed"] | (long_df["passed_threshold"] == 1)
    long_df["counts"] = np.where(keep, long_df["counts"], 0.0)
    return long_df[["site","wildtype","codon","counts"]]

def _long_to_wide(df_long: pd.DataFrame) -> pd.DataFrame:
    wide = df_long.pivot_table(index=["site","wildtype"], columns="codon", values="counts",
                               aggfunc="sum", fill_value=0.0).reset_index().sort_values("site")
    return wide[["site","wildtype"] + [c for c in wide.columns if c not in ("site","wildtype")]]

# -------------------------
# Stage 1: prepare
# -------------------------
def cmd_prepare(args):
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    files = _gather_files(RAW_DIR)

    # Background thresholds
    background_thresholds = {}
    def _calc_bg(path: str) -> float:
        df = pd.read_csv(path)
        codon_cols = [c for c in df.columns if c not in ("site","wildtype")]
        df[codon_cols] = df[codon_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        df_bg = df[df["site"].isin(UNMUT_SITES_FOR_BG)].copy()
        return _compute_mean_non_wt_count(df_bg, codon_cols)

    for path in files["pre"] + files["post"]:
        name = _sample_basename(path)
        background_thresholds[name] = 0.0 if name.startswith("post") else _calc_bg(path)

    thr_df = pd.DataFrame({"sample": list(background_thresholds.keys()),
                           "threshold": list(background_thresholds.values())}).sort_values("sample")
    thr_df.to_csv(QC_DIR / "background_thresholds.csv", index=False)

    # Variant dicts
    lai_v = _load_variants_with_wt(Path("LAIvariantproportions_with_wildtype.csv"))
    d1203_v = _load_variants_with_wt(Path("1203variantproportions_with_wildtype.csv"))

    def _write_filtered(file_list: List[str], variants: Dict[int,set]):
        for path in file_list:
            name = _sample_basename(path)
            thr = background_thresholds.get(name, 0.0)
            df_long = _melt_and_filter_one(path, thr, variants)
            df_wide = _long_to_wide(df_long)
            outp = OUT_DIR / f"{name}_codoncounts.csv"
            df_wide.to_csv(outp, index=False)

    # Split by homolog
    pre_files_by_h = {"LAI":[], "1203":[]}
    post_files_by_h = {"LAI":[], "1203":[]}
    for path in files["pre"]:
        pre_files_by_h[_homolog_from_name(_sample_basename(path))].append(path)
    for path in files["post"]:
        post_files_by_h[_homolog_from_name(_sample_basename(path))].append(path)

    # Filter per-rep and merged PRE
    _write_filtered(pre_files_by_h["LAI"],  lai_v)
    _write_filtered(pre_files_by_h["1203"], d1203_v)
    _write_filtered(post_files_by_h["LAI"],  lai_v)
    _write_filtered(post_files_by_h["1203"], d1203_v)

    # Pooled PRE (merged) per homolog — with cross-replicate consensus filter.
    # Non-WT, non-designed codons are only retained if they exceeded the per-sample
    # background threshold in at least min_reps_passing replicates, preventing
    # singleton observations (e.g. 0/0/16) from surviving the merge.
    def _write_pre_merged(file_list, variants, homolog, min_reps_passing=2):
        if not file_list: return
        rep_dfs = [
            _melt_and_flag_one(p, background_thresholds.get(_sample_basename(p), 0.0), variants)
            for p in file_list
        ]
        combined = pd.concat(rep_dfs, ignore_index=True)
        rep_pass_counts = (
            combined.groupby(["site","codon"], as_index=False)["passed_threshold"]
            .sum().rename(columns={"passed_threshold": "n_reps_passing"})
        )
        merged_long = (
            combined.groupby(["site","wildtype","codon"], as_index=False)
            .agg(counts=("counts","sum"), is_wt=("is_wt","any"), is_designed=("is_designed","any"))
            .merge(rep_pass_counts, on=["site","codon"], how="left")
        )
        keep = (
            merged_long["is_wt"] |
            merged_long["is_designed"] |
            (merged_long["n_reps_passing"] >= min_reps_passing)
        )
        merged_long["counts"] = np.where(keep, merged_long["counts"], 0.0)
        df_wide = _long_to_wide(merged_long[["site","wildtype","codon","counts"]])
        df_wide.to_csv(OUT_DIR / f"mergedpre{homolog}_codoncounts.csv", index=False)

    _write_pre_merged(pre_files_by_h["LAI"],  lai_v,  "LAI")
    _write_pre_merged(pre_files_by_h["1203"], d1203_v, "1203")

# -------------------------
# Stage 2: enrich
# -------------------------
def _aa_of(codon: str) -> str:
    _c2a = {
        'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
        'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
        'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
        'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
        'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
        'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
        'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
        'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
    c = str(codon).upper().replace("U","T")
    return _c2a.get(c, "X")

def _wide_to_long(path: Path, sample_name: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    codon_cols = [c for c in df.columns if c not in ("site","wildtype")]
    df[codon_cols] = df[codon_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    df = df[(df["site"] >= OUTPUT_SITE_MIN) & (df["site"] <= OUTPUT_SITE_MAX)].copy()

    melted = df.melt(id_vars=["site","wildtype"], value_vars=codon_cols,
                     var_name="codon", value_name="counts")
    melted["counts"] = melted["counts"].astype(float)
    melted["counts_w_p"] = melted["counts"] + PSEUDOCOUNT
    melted["site_sum_w_p"] = melted.groupby("site")["counts_w_p"].transform("sum")
    melted["freqs_w_p"] = melted["counts_w_p"] / melted["site_sum_w_p"]
    melted["is_wt"] = melted["codon"] == melted["wildtype"]

    wt_freq = melted[melted["is_wt"]].set_index("site")["freqs_w_p"]
    melted["wt_freq_w_p"] = melted["site"].map(wt_freq).fillna(0.0)

    melted["wt_aa"] = melted["wildtype"].apply(_aa_of)
    melted["aa"]    = melted["codon"].apply(_aa_of)
    melted["sample"] = sample_name
    return melted[["site","wildtype","codon","counts","counts_w_p","freqs_w_p",
                   "wt_freq_w_p","wt_aa","aa","sample"]]

def cmd_enrich(args):
    pre_LAI  = OUT_DIR / "mergedpreLAI_codoncounts.csv"
    pre_1203 = OUT_DIR / "mergedpre1203_codoncounts.csv"
    post_paths = sorted(glob.glob(str(OUT_DIR / "post*R*_codoncounts.csv")))
    if not pre_LAI.exists() or not pre_1203.exists() or not post_paths:
        raise SystemExit("Required filtered codoncounts missing; run 'prepare' first.")

    rows = [
        _wide_to_long(pre_LAI,  "mergedpreLAI"),
        _wide_to_long(pre_1203, "mergedpre1203"),
    ] + [_wide_to_long(Path(p), _sample_basename(p)) for p in post_paths]
    counts_df = pd.concat(rows, ignore_index=True)
    counts_df["homolog"] = counts_df["sample"].apply(lambda s: "LAI" if "LAI" in s else ("1203" if "1203" in s else "unknown"))
    counts_df["site"] = counts_df["site"].astype(int)
    counts_df.to_csv("counts_df.csv", index=False)

    enrich_parts = []
    for path in post_paths:
        post_name = _sample_basename(path)
        strain = "LAI" if "LAI" in post_name else "1203"
        pre_name = f"mergedpre{strain}"

        pre = counts_df[counts_df["sample"] == pre_name].copy()
        post = counts_df[counts_df["sample"] == post_name].copy()
        merged = pre.merge(post, on=["site","wildtype","codon","wt_aa","aa"], suffixes=("_pre","_post"))

        keep = (merged["counts_pre"] > 0) & ((merged["counts_pre"] > 15) | (merged["counts_post"] > 15))
        merged = merged[keep].copy()

        merged["mut_ratio"] = merged["freqs_w_p_post"] / merged["freqs_w_p_pre"].replace(0, np.nan)
        merged["wt_ratio"]  = merged["wt_freq_w_p_post"] / merged["wt_freq_w_p_pre"].replace(0, np.nan)
        merged["enrichment_ratio"]     = merged["mut_ratio"] / merged["wt_ratio"]
        merged["log_enrichment_ratio"] = np.log2(merged["enrichment_ratio"].replace(0, np.nan))
        # log_enrichment_ratio is already WT-centered (log2 of mut_ratio / wt_ratio);
        # no separate log2_enrichment_relWT column is needed or computed.

        merged["wt_ok_for_centering"] = (merged["wt_freq_w_p_pre"] >= WT_MIN_FREQ) & (merged["wt_freq_w_p_post"] >= WT_MIN_FREQ)

        merged["sample_post"] = post_name
        merged["homolog_pre"] = strain
        enrich_parts.append(merged)

    enrich_df = pd.concat(enrich_parts, ignore_index=True)
    enrich_df["site"] = enrich_df["site"].astype(int)
    enrich_df.to_csv("enrich_df.csv", index=False)

# -------------------------
# Stage 3: replicate-qc
# -------------------------
def cmd_replicate_qc(args):
    df = pd.read_csv("enrich_df.csv")
    # log_enrichment_ratio is already WT-centered; no separate column needed
    if USE_WT_CENTERING:
        df = df[df["wt_ok_for_centering"].fillna(False)]

    df_sc = df[(df["aa"] != df["wt_aa"]) & (df["aa"] != "*")]
    df_sc = df_sc[df_sc["site"].between(OUTPUT_SITE_MIN, OUTPUT_SITE_MAX)].copy()
    df_sc["sample_group"] = df_sc["sample_post"].apply(lambda s: "LAI" if "LAI" in s else "1203")

    codon_long = (
        df_sc.assign(key=lambda d: d["site"].astype(str) + "|" + d["codon"])
             [["sample_post","key","log_enrichment_ratio"]]
             .rename(columns={"log_enrichment_ratio": "score"})
    )
    P_codon = codon_long.pivot(index="key", columns="sample_post", values="score")

    site_long = (
        df_sc.groupby(["sample_post","site"], as_index=False)["log_enrichment_ratio"]
             .median()
             .assign(key=lambda d: d["site"].astype(str))
             [["sample_post","key","log_enrichment_ratio"]]
             .rename(columns={"log_enrichment_ratio": "score"})
    )
    P_site = site_long.pivot(index="key", columns="sample_post", values="score")

    def _pairs(cols, filt):
        arr = [c for c in cols if filt in c]
        return [(arr[i], arr[j]) for i in range(len(arr)) for j in range(i+1, len(arr))]

    samples_all = sorted(P_codon.columns)
    pair_lai = _pairs(samples_all, "LAI")
    pair_1203 = _pairs(samples_all, "1203")
    pair_inter = [(a,b) for a in samples_all for b in samples_all if ("LAI" in a and "1203" in b)]

    def _scatter_grid(P, pair_list, title, fname):
        if not pair_list: return
        n = len(pair_list); ncols = min(3, n); nrows = (n + ncols - 1) // ncols
        fig, axes = plt.subplots(nrows, ncols, figsize=(4*ncols, 4*nrows))
        axes = np.array(axes).ravel()
        for ax, (a,b) in zip(axes, pair_list):
            x, y = P.get(a), P.get(b)
            if x is None or y is None: ax.axis("off"); continue
            valid = x.notna() & y.notna()
            if valid.sum() < 3: ax.axis("off"); continue
            xx, yy = x[valid].astype(float).values, y[valid].astype(float).values
            lo, hi = np.nanpercentile(np.concatenate([xx,yy]), [1, 99])
            pad = 0.05 * (hi - lo if hi > lo else 1.0)
            ax.set_xlim(lo - pad, hi + pad); ax.set_ylim(lo - pad, hi + pad)
            ax.scatter(xx, yy, s=10, alpha=0.5, edgecolors="none")
            ax.plot([lo, hi],[lo, hi], ls="--", c="gray")
            rho_s = spearmanr(xx, yy).correlation
            rho_p = np.corrcoef(xx, yy)[0,1]
            ax.set_title(f"{a} vs {b}\nSpearman={rho_s:.2f}, Pearson={rho_p:.2f}, n={valid.sum()}")
        for ax in axes[len(pair_list):]:
            ax.axis("off")
        plt.suptitle(title); plt.tight_layout()
        plt.savefig(FIG_DIR / fname, bbox_inches="tight"); plt.close()

    def _sign_agree(P, pair_list, title, fname):
        rows = []
        for a,b in pair_list:
            x, y = P.get(a), P.get(b)
            if x is None or y is None: continue
            valid = x.notna() & y.notna()
            if valid.sum() < 3: continue
            xx, yy = x[valid].astype(float).values, y[valid].astype(float).values
            pct = 100 * np.mean(np.sign(xx) == np.sign(yy))
            rows.append({"pair": f"{a} vs {b}", "sign_agree_pct": pct, "n": int(valid.sum())})
        if not rows: return
        dfm = pd.DataFrame(rows)
        plt.figure(figsize=(max(6, 1.2*len(rows)), 3.5))
        plt.bar(dfm["pair"], dfm["sign_agree_pct"])
        plt.xticks(rotation=45, ha="right"); plt.ylim(0, 100)
        plt.ylabel("Sign Agreement (%)"); plt.title(title); plt.tight_layout()
        plt.savefig(FIG_DIR / fname, bbox_inches="tight"); plt.close()

    FIG_DIR.mkdir(exist_ok=True, parents=True)
    for level, P in [("codon", P_codon), ("site", P_site)]:
        _scatter_grid(P, pair_lai,   f"{level.title()}-level LAI",   f"scatter_{level}_LAI.pdf")
        _scatter_grid(P, pair_1203,  f"{level.title()}-level 1203",  f"scatter_{level}_1203.pdf")
        _scatter_grid(P, pair_inter, f"{level.title()}-level Inter", f"scatter_{level}_interstrain.pdf")
    _sign_agree(P_codon, pair_lai,   "Codon Sign Agreement LAI",   "sign_agree_codon_LAI.pdf")
    _sign_agree(P_codon, pair_1203,  "Codon Sign Agreement 1203",  "sign_agree_codon_1203.pdf")
    _sign_agree(P_codon, pair_inter, "Codon Sign Agreement Inter", "sign_agree_codon_interstrain.pdf")

# -------------------------
# Stage 4: site-stats
# -------------------------
def cmd_site_stats(args):
    df = pd.read_csv("enrich_df.csv")
    if USE_WT_CENTERING:
        df = df[df["wt_ok_for_centering"].fillna(False)]
    # log_enrichment_ratio is already WT-centered; no reassignment needed

    def _rep_from_name(name: str):
        m = re.search(r"(R\d+)$", str(name)); return m.group(1) if m else None
    def _strain_from_name(name: str):
        name = str(name)
        return "LAI" if "LAI" in name else ("1203" if "1203" in name else "unknown")

    df["replicate"]    = df["sample_post"].apply(_rep_from_name)
    df["sample_group"] = df["sample_post"].apply(_strain_from_name)
    # Exclude WT self-substitutions, stop codons, and Met (missense-only, matching updated notebook)
    df = df[(df["aa"] != df["wt_aa"]) & (df["aa"] != "*") & (df["aa"] != "M")]
    df = df[df["site"].between(OUTPUT_SITE_MIN, OUTPUT_SITE_MAX)]

    # dynamic replicate sets
    sample_mapping = {grp: sorted(df[df["sample_group"]==grp]["sample_post"].dropna().unique().tolist())
                      for grp in ["LAI","1203"]}
    df_plot = pd.concat([df[(df["sample_group"]==grp) & (df["sample_post"].isin(reps))]
                         for grp, reps in sample_mapping.items()], ignore_index=True)

    # Unique variant counts per site
    unique_counts = (df_plot.groupby(["sample_group","site"])["aa"].nunique()
                            .rename("unique_variant_count").reset_index())
    unique_counts.to_excel("unique_variant_counts_median.xlsx", index=False)
    ok_sites = {
        grp: set(unique_counts.query("sample_group == @grp and unique_variant_count >= @MIN_UNIQUE_VARIANTS_FOR_STATS")["site"])
        for grp in ["LAI","1203"]
    }
    all_sites = list(range(OUTPUT_SITE_MIN, OUTPUT_SITE_MAX+1))

    # Split by strain
    df_lai = df_plot[df_plot["sample_group"]=="LAI"].copy()
    df_1203 = df_plot[df_plot["sample_group"]=="1203"].copy()

    LAI_median = float(np.nanmedian(df_lai["log_enrichment_ratio"])) if not df_lai.empty else np.nan
    D1203_median = float(np.nanmedian(df_1203["log_enrichment_ratio"])) if not df_1203.empty else np.nan

    def _overall_site_level_median(df_group: pd.DataFrame, ok_site_set: set) -> float:
        site_meds = df_group.groupby("site")["log_enrichment_ratio"].median()
        if ok_site_set:
            site_meds = site_meds[site_meds.index.isin(ok_site_set)]
        return float(np.nanmedian(site_meds)) if len(site_meds) > 0 else np.nan

    LAI_sitelevel_med = _overall_site_level_median(df_lai, ok_sites["LAI"])
    D1203_sitelevel_med = _overall_site_level_median(df_1203, ok_sites["1203"])

    # Per-site Wilcoxon vs global + BH-FDR
    alpha = 0.05; fdr_thresh = 0.10
    def _n_unique_site(df_group): return (df_group.groupby("site")["aa"].nunique()).to_dict()

    def site_wilcoxon_table(df_group: pd.DataFrame, global_median: float, ok_site_set: set, n_unique_map: dict) -> pd.DataFrame:
        rows = []
        for site in all_sites:
            vals = df_group.loc[df_group["site"] == site, "log_enrichment_ratio"].to_numpy()
            nuq = int(n_unique_map.get(site, 0))
            use = (site in ok_site_set) and (vals.size > 0)
            if not use:
                rows.append({"site":site, "site_median":np.nan, "overall_median":global_median,
                             "delta_median":np.nan, "p_less":np.nan, "p_greater":np.nan,
                             "p_two":np.nan, "n_eff":0, "direction":"Equal",
                             "p_sig_nominal_two":False, "n_unique":nuq, "use_for_stats":False})
                continue
            diffs = vals - global_median
            diffs = diffs[~np.isnan(diffs)]; nonzero = diffs[diffs != 0]
            n_eff = nonzero.size
            if n_eff == 0:
                p_less = p_greater = p_two = np.nan
            else:
                p_less    = wilcoxon(diffs, alternative="less", zero_method="wilcox").pvalue
                p_greater = wilcoxon(diffs, alternative="greater", zero_method="wilcox").pvalue
                p_two     = wilcoxon(diffs, alternative="two-sided", zero_method="wilcox").pvalue
            site_median = float(np.nanmedian(vals))
            delta = site_median - global_median
            direction = "Lower" if np.isfinite(delta) and delta < 0 else ("Higher" if np.isfinite(delta) and delta > 0 else "Equal")
            rows.append({"site":site, "site_median":site_median, "overall_median":global_median,
                         "delta_median":delta, "p_less":p_less, "p_greater":p_greater,
                         "p_two":p_two, "n_eff":n_eff, "direction":direction,
                         "p_sig_nominal_two": (p_two < alpha) if np.isfinite(p_two) else False,
                         "n_unique":nuq, "use_for_stats":True})
        out = pd.DataFrame(rows)
        out["q_two_bh"] = np.nan
        m2 = out["use_for_stats"] & out["p_two"].notna()
        if m2.any():
            out.loc[m2, "q_two_bh"] = multipletests(out.loc[m2, "p_two"], method="fdr_bh")[1]
        out["sig_two_bh"] = out["q_two_bh"] <= fdr_thresh

        out["p_dir"] = np.where(out["direction"]=="Lower", out["p_less"],
                         np.where(out["direction"]=="Higher", out["p_greater"], np.nan))
        out["q_dir_bh"] = np.nan
        md = out["use_for_stats"] & out["p_dir"].notna()
        if md.any():
            out.loc[md, "q_dir_bh"] = multipletests(out.loc[md, "p_dir"], method="fdr_bh")[1]
        out["sig_dir_bh"] = out["q_dir_bh"] <= fdr_thresh
        return out

    lai_nu = _n_unique_site(df_lai); d1203_nu = _n_unique_site(df_1203)
    lai_sig = site_wilcoxon_table(df_lai, LAI_median, ok_sites["LAI"], lai_nu);    lai_sig["sample_group"] = "LAI"
    d1203_sig = site_wilcoxon_table(df_1203, D1203_median, ok_sites["1203"], d1203_nu); d1203_sig["sample_group"] = "1203"
    significance_results = pd.concat([lai_sig, d1203_sig], ignore_index=True)
    significance_results.to_csv("site_significance_full.csv", index=False)

    # Replicate-consistent gated lists
    key_cols = ["sample_group","site","direction"]
    sig_two = significance_results[(significance_results["use_for_stats"]) &
                                   (significance_results["sig_two_bh"]) &
                                   (significance_results["direction"]!="Equal")][key_cols].drop_duplicates()
    sig_dir = significance_results[(significance_results["use_for_stats"]) &
                                   (significance_results["sig_dir_bh"]) &
                                   (significance_results["direction"]!="Equal")][key_cols].drop_duplicates()

    # per-rep medians and depth
    gmed = (df_plot.groupby("sample_post")["log_enrichment_ratio"].median().rename("gmed").reset_index())
    site_rep = (df_plot.groupby(["sample_group","sample_post","site"])["log_enrichment_ratio"]
                       .median().rename("site_med").reset_index())
    M = site_rep.merge(gmed, on="sample_post", how="left")
    M["delta"] = M["site_med"] - M["gmed"]
    M["direction"] = np.where(M["delta"]>0, "Higher", np.where(M["delta"]<0, "Lower", "Equal"))
    if {"counts_pre","counts_post"}.issubset(df_plot.columns):
        depth_rep_site = (df_plot.assign(depth=df_plot["counts_pre"] + df_plot["counts_post"])
                                .groupby(["sample_group","sample_post","site"])["depth"].median()
                                .rename("med_depth").reset_index())
        M = M.merge(depth_rep_site, on=["sample_group","sample_post","site"], how="left")
    else:
        M["med_depth"] = np.nan

    ok = M[M["med_depth"] >= DEPTH_TH_FOR_CONSISTENCY]
    rows = []
    for grp, ggrp in ok.groupby("sample_group"):
        for site, g in ggrp.groupby("site"):
            vc = g["direction"].value_counts()
            if vc.get("Higher", 0) >= 2: rows.append((grp, int(site), "Higher"))
            if vc.get("Lower",  0) >= 2: rows.append((grp, int(site), "Lower"))
    consis = pd.DataFrame(rows, columns=key_cols).drop_duplicates()

    def _gate(callset, cons):
        if callset is None or callset.empty or cons is None or cons.empty:
            return pd.DataFrame(columns=key_cols)
        return callset.merge(cons, on=key_cols, how="inner").drop_duplicates()

    both_g = _gate(sig_two.merge(sig_dir, on=key_cols, how="inner"), consis)
    dir_only_g = _gate(sig_dir.merge(sig_two.assign(_in_two=True), on=key_cols, how="left").query("_in_two.isna()")[key_cols], consis)
    two_only_g = _gate(sig_two.merge(sig_dir.assign(_in_dir=True), on=key_cols, how="left").query("_in_dir.isna()")[key_cols], consis)

    def _union_tagged(both, donly, tonly):
        rows = []
        for dfc, tag in [(both,"both"), (donly,"directional_only"), (tonly,"two_sided_only")]:
            if dfc is not None and not dfc.empty:
                t = dfc.copy(); t["support"] = tag; rows.append(t)
        return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=key_cols+["support"])

    summary_gated = _union_tagged(both_g, dir_only_g, two_only_g).sort_values(["sample_group","direction","site"])
    summary_gated.to_csv("replicate_consistent_BH_calls.csv", index=False)
    FIG_DIR.mkdir(exist_ok=True, parents=True)

# -------------------------
# Stage 5: conservation
# -------------------------
def _read_fasta_align(path: Path):
    names, seqs = [], []
    cur_name, cur = None, []
    with open(path, "r") as f:
        for line in f:
            t = line.strip()
            if not t: continue
            if t.startswith(">"):
                if cur_name is not None:
                    names.append(cur_name); seqs.append("".join(cur))
                cur_name, cur = t[1:].split()[0], []
            else:
                cur.append(t)
        if cur_name is not None:
            names.append(cur_name); seqs.append("".join(cur))
    return names, seqs

def cmd_conservation(args):
    align_path = Path(args.alignment)
    if not align_path.exists():
        raise SystemExit(f"Missing alignment FASTA: {align_path}")
    names, seqs = _read_fasta_align(align_path)
    if not seqs: raise SystemExit("No sequences in alignment.")
    L = len(seqs[0])
    if any(len(s)!=L for s in seqs):
        raise SystemExit("All alignment sequences must be same length.")

    def pct_vs_modal(col_chars):
        non_gap = [c for c in col_chars if c not in ("-",".")]
        if not non_gap: return np.nan
        modal, _ = Counter(non_gap).most_common(1)[0]
        return 100.0 * sum(c==modal for c in non_gap) / len(non_gap)

    def shannon_entropy(col_chars):
        non_gap = [c for c in col_chars if c not in ("-",".")]
        if not non_gap: return np.nan
        total = len(non_gap); counts = Counter(non_gap)
        return -sum((cnt/total)*math.log(cnt/total) for cnt in counts.values())

    pct_id, Hs = [], []
    for i in range(L):
        col = [s[i] for s in seqs]
        pct_id.append(pct_vs_modal(col)); Hs.append(shannon_entropy(col))

    df_cons = pd.DataFrame({"site": np.arange(1, L+1, dtype=int),
                            "pct_identity_consensus": pct_id,
                            "H_nat_nats": Hs})
    # get per-site medians from site_stats stage
    if Path("site_significance_full.csv").exists():
        sig = pd.read_csv("site_significance_full.csv")
        df_lai_meds  = sig[["site","site_median","sample_group"]].query("sample_group=='LAI'")  .rename(columns={"site_median":"LAI_median"}).drop(columns=["sample_group"]).drop_duplicates("site")
        df_1203_meds = sig[["site","site_median","sample_group"]].query("sample_group=='1203'").rename(columns={"site_median":"1203_median"}).drop(columns=["sample_group"]).drop_duplicates("site")
    else:
        # fallback
        enr = pd.read_csv("enrich_df.csv")
        if USE_WT_CENTERING:
            enr = enr[enr["wt_ok_for_centering"].fillna(False)]
        df_lai_meds  = enr[enr["sample_post"].str.contains("LAI", na=False)].groupby("site", as_index=False)["log_enrichment_ratio"].median().rename(columns={"log_enrichment_ratio": "LAI_median"})
        df_1203_meds = enr[enr["sample_post"].str.contains("1203", na=False)].groupby("site", as_index=False)["log_enrichment_ratio"].median().rename(columns={"log_enrichment_ratio": "1203_median"})

    df_plot = (df_cons.merge(df_lai_meds, on="site", how="left")
                      .merge(df_1203_meds, on="site", how="left")
                      .query("@OUTPUT_SITE_MIN <= site <= @OUTPUT_SITE_MAX").sort_values("site"))

    def _smooth(x, window=9):
        s = pd.Series(x, index=df_plot["site"])
        return s.rolling(window=window, center=True, min_periods=1).mean().values

    df_plot["pctid_consensus_smooth"] = _smooth(df_plot["pct_identity_consensus"])
    df_plot["H_nat_nats_smooth"] = _smooth(df_plot["H_nat_nats"])

    def _dual_axis(dfp, strain, color, mode, out_svg):
        ycol = f"{strain}_median"
        cons_id = ("pct_identity_consensus", "pctid_consensus_smooth")
        cons_H = ("H_nat_nats", "H_nat_nats_smooth")

        def _pick(base_col, smooth_col, mode):
            if mode=="raw": return [(base_col, dict(alpha=0.9, ls="-", lw=1.5, label_suffix=""))]
            if mode=="smooth": return [(smooth_col, dict(alpha=1.0, ls="--", lw=1.8, label_suffix=" (smoothed)"))]
            return [(base_col, dict(alpha=0.25, ls="-", lw=1.0, label_suffix=" (raw)")),
                    (smooth_col, dict(alpha=1.0, ls="--", lw=1.8, label_suffix=" (smoothed)"))]

        # % identity panel
        plt.figure(figsize=(11,3.8))
        ax = plt.gca()
        sub = dfp[["site", ycol]].dropna()
        ax.plot(sub["site"], sub[ycol], color=color, label=f"{strain} median enrichment")
        ax.set_xlabel("Vif residue (site)"); ax.set_ylabel("Median log2 enrichment")
        ax2 = ax.twinx()
        for col, st in _pick(*cons_id, mode):
            ax2.plot(dfp["site"], dfp[col], color="black", alpha=st["alpha"], ls=st["ls"], lw=st["lw"],
                     label="% identity"+st["label_suffix"])
        ax2.set_ylabel("Percent identity (%)"); ax2.set_ylim(100, 0)
        h1,l1 = ax.get_legend_handles_labels(); h2,l2 = ax2.get_legend_handles_labels()
        ax.legend(h1+h2, l1+l2, loc="center left", bbox_to_anchor=(1.01,0.5))
        plt.tight_layout(); plt.savefig(SUPP_DIR / out_svg, bbox_inches="tight"); plt.close()

        # Entropy panel
        plt.figure(figsize=(11,3.8))
        ax = plt.gca()
        ax.plot(sub["site"], sub[ycol], color=color, label=f"{strain} median enrichment")
        ax.set_xlabel("Vif residue (site)"); ax.set_ylabel("Median log2 enrichment")
        ax2 = ax.twinx()
        for col, st in _pick(*cons_H, mode):
            ax2.plot(dfp["site"], dfp[col], color="black", alpha=st["alpha"], ls=st["ls"], lw=st["lw"],
                     label="Shannon entropy"+st["label_suffix"])
        ax2.set_ylabel("Entropy (nats)")
        h1,l1 = ax.get_legend_handles_labels(); h2,l2 = ax2.get_legend_handles_labels()
        ax.legend(h1+h2, l1+l2, loc="center left", bbox_to_anchor=(1.01,0.5))
        plt.tight_layout(); plt.savefig(SUPP_DIR / out_svg.replace("_pctid_", "_entropy_"), bbox_inches="tight"); plt.close()

    FIG_DIR.mkdir(exist_ok=True, parents=True); SUPP_DIR.mkdir(exist_ok=True, parents=True)
    _dual_axis(df_plot, "LAI",  GREEN,  args.mode, "LAI_median_vs_pctid_{mode}.svg".format(mode=args.mode))
    _dual_axis(df_plot, "1203", PURPLE, args.mode, "1203_median_vs_pctid_{mode}.svg".format(mode=args.mode))

# -------------------------
# Stage 6: cross-strain
# -------------------------
def cmd_cross_strain(args):
    """
    LAI vs 1203 site-median comparison.
    Significance is NOT assessed with a formal test. Instead, sites with
    |median_LAI - median_1203| >= DELTA_THRESH are highlighted, matching
    cell 10 of site_level_analyses_updated_v2.py.
    """
    DELTA_THRESH = 1.5
    MIN_UNIQUE   = MIN_UNIQUE_VARIANTS_FOR_STATS

    df = pd.read_csv("enrich_df.csv")
    if USE_WT_CENTERING:
        df = df[df["wt_ok_for_centering"].fillna(False)]
    df = df[(df["aa"] != df["wt_aa"]) & (df["aa"] != "*") & (df["aa"] != "M")]
    df = df[df["site"].between(OUTPUT_SITE_MIN, OUTPUT_SITE_MAX)]

    df["replicate"]    = df["sample_post"].str.extract(r"(R\d+)$")
    df["sample_group"] = df["sample_post"].apply(
        lambda s: "LAI" if "LAI" in s else ("1203" if "1203" in s else "unknown"))

    sample_mapping = {
        "LAI":  ["postLAIR1","postLAIR2","postLAIR3"],
        "1203": ["post1203R1","post1203R2","post1203R3"],
    }
    df_plot = pd.concat([
        df[(df["sample_group"] == grp) & (df["sample_post"].isin(reps))]
        for grp, reps in sample_mapping.items()
    ], ignore_index=True)

    # Coverage filter: require MIN_UNIQUE unique variants in BOTH strains
    unique_counts = (
        df_plot.groupby(["sample_group","site"])["aa"]
               .nunique().rename("n_unique").reset_index()
    )
    ok_sites = {
        grp: set(unique_counts.loc[
            (unique_counts["sample_group"] == grp) &
            (unique_counts["n_unique"] >= MIN_UNIQUE), "site"])
        for grp in ["LAI","1203"]
    }
    shared_ok = ok_sites["LAI"] & ok_sites["1203"]
    df_plot = df_plot[df_plot["site"].isin(shared_ok)].copy()

    # Site medians per strain
    df_lai  = df_plot[df_plot["sample_group"] == "LAI"]
    df_1203 = df_plot[df_plot["sample_group"] == "1203"]

    lai_meds  = df_lai.groupby("site")["log_enrichment_ratio"].median().reset_index(name="median_LAI")
    s1203_meds = df_1203.groupby("site")["log_enrichment_ratio"].median().reset_index(name="median_1203")
    site_summary = lai_meds.merge(s1203_meds, on="site", how="inner")

    # WT amino acids per strain
    wt_lai  = (df[df["sample_post"].str.contains("LAI",  na=False)]
               .groupby("site")["wt_aa"].first().reset_index().rename(columns={"wt_aa":"wt_aa_LAI"}))
    wt_1203 = (df[df["sample_post"].str.contains("1203", na=False)]
               .groupby("site")["wt_aa"].first().reset_index().rename(columns={"wt_aa":"wt_aa_1203"}))
    site_summary = (site_summary
                    .merge(wt_lai,  on="site", how="left")
                    .merge(wt_1203, on="site", how="left"))

    site_summary["delta_median"] = site_summary["median_LAI"] - site_summary["median_1203"]
    site_summary["abs_delta"]    = site_summary["delta_median"].abs()
    site_summary["same_wt"]      = site_summary["wt_aa_LAI"] == site_summary["wt_aa_1203"]
    site_summary["direction"]    = np.where(
        site_summary["delta_median"] > 0,
        "Less constrained in LAI", "Less constrained in 1203")
    site_summary["highlight"]    = site_summary["abs_delta"] >= DELTA_THRESH

    print(f"\nSites with |median_LAI - median_1203| >= {DELTA_THRESH}: {site_summary['highlight'].sum()}")
    print(site_summary.loc[site_summary["highlight"],
          ["site","wt_aa_LAI","wt_aa_1203","median_LAI","median_1203","delta_median","abs_delta","direction"]]
          .sort_values("site").round(3).to_string(index=False))

    # Plot: scatter of site medians, colored/labeled by direction if |Δ| >= threshold
    FIG_DIR.mkdir(exist_ok=True, parents=True)
    color_map = {
        "Less constrained in LAI":  "#1a9850",
        "Less constrained in 1203": "#c51b7d",
    }
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    for _, row in site_summary.iterrows():
        marker = "o" if row["same_wt"] else "^"
        if row["highlight"]:
            fc = color_map[row["direction"]]; ec = "gray"; alpha = 0.9; z = 3
        else:
            fc = "white"; ec = "black"; alpha = 0.45; z = 2
        ax.scatter(row["median_LAI"], row["median_1203"],
                   s=220, marker=marker, facecolor=fc, edgecolor=ec,
                   linewidth=1.2, alpha=alpha, zorder=z)

    lims_all = np.concatenate([site_summary["median_LAI"].values, site_summary["median_1203"].values])
    pad = (lims_all.max() - lims_all.min()) * 0.06
    lims = [lims_all.min() - pad, lims_all.max() + pad]
    ax.plot(lims, lims, ls="--", color="gray", lw=2, alpha=0.8, zorder=1)
    ax.set_xlim(lims); ax.set_ylim(lims)

    for _, row in site_summary[site_summary["highlight"]].iterrows():
        ax.annotate(str(int(row["site"])),
                    (row["median_LAI"], row["median_1203"]),
                    textcoords="offset points", xytext=(4,4),
                    fontsize=12, color=color_map[row["direction"]], weight="bold")

    ax.set_xlabel("LAI vif site median log enrichment", fontsize=16)
    ax.set_ylabel("1203 vif site median log enrichment", fontsize=16)
    for spine in ["top","right"]:
        ax.spines[spine].set_visible(False)
    plt.tight_layout()
    out_stem = f"site_median_delta_ge_{str(DELTA_THRESH).replace('.','p')}"
    fig.savefig(FIG_DIR / f"{out_stem}.pdf", bbox_inches="tight", dpi=300)
    fig.savefig(FIG_DIR / f"{out_stem}.png", bbox_inches="tight", dpi=300)
    plt.close(fig)

# -------------------------
# CLI
# -------------------------
def parse_args(argv: Iterable[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Site-level analysis pipeline (publication-ready CLI).")
    p.add_argument("--log-level", default="INFO")
    sub = p.add_subparsers(dest="cmd", required=True)

    s1 = sub.add_parser("prepare", help="Estimate background, filter codoncounts, write pooled PRE tables.")
    s2 = sub.add_parser("enrich", help="Build counts_df and enrich_df (variant enrichment vs pooled pre).")
    s3 = sub.add_parser("replicate-qc", help="Replicate correlation/sign-agreement grids.")
    s4 = sub.add_parser("site-stats", help="Per-site Wilcoxon vs global median + BH-FDR; replicate-consistent lists.")
    s5 = sub.add_parser("conservation", help="Dual-axis plots vs consensus %identity / Shannon entropy.")
    s5.add_argument("--alignment", type=Path, default=Path("subtype_ref_protein.fasta"))
    s5.add_argument("--mode", choices=["raw","smooth","overlay"], default="raw", help="Line mode for conservation tracks.")
    s6 = sub.add_parser("cross-strain", help="LAI vs 1203 site medians: highlight |Δmedian| >= 1.5 + scatter plot.")

    return p.parse_args(list(argv) if argv is not None else None)

def main(argv: Iterable[str] | None = None) -> int:
    args = parse_args(argv)
    if args.cmd == "prepare":       cmd_prepare(args)
    elif args.cmd == "enrich":      cmd_enrich(args)
    elif args.cmd == "replicate-qc":cmd_replicate_qc(args)
    elif args.cmd == "site-stats":  cmd_site_stats(args)
    elif args.cmd == "conservation":cmd_conservation(args)
    elif args.cmd == "cross-strain":cmd_cross_strain(args)
    else:
        raise SystemExit("Unknown command")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
