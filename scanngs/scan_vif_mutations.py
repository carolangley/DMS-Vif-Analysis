#!/usr/bin/env python3
"""
scan_vif_mutations.py
─────────────────────
Scans NGS reads from NCBI BioProject PRJNA506879 for user-specified Vif
mutations, linking each sample to its cell line, replicate, and generation.

External tool requirements (must be in PATH):
  • sra-toolkit   https://github.com/ncbi/sra-tools   (fasterq-dump)
  • minimap2      https://github.com/lh3/minimap2
  • samtools      https://www.htslib.org/

Python requirements:
  pip install -r requirements.txt

Workflow
────────
  Step 1 – fetch the HXB2 Vif reference sequence from NCBI:
    python scan_vif_mutations.py fetch-ref

  Step 2 – download SRA run metadata (cell line / replicate / generation):
    python scan_vif_mutations.py fetch-metadata

  Step 3 – download FASTQ files:
    python scan_vif_mutations.py download [--run-ids SRR1,SRR2]

  Step 4 – align reads to the Vif reference:
    python scan_vif_mutations.py align [--run-ids SRR1,SRR2]

  Step 5 – scan for a specific mutation:
    python scan_vif_mutations.py scan --mutation K22E [--min-freq 0.01] [--min-depth 20]

  Or run the full pipeline in one shot:
    python scan_vif_mutations.py run-all --mutation K22E

Notes on mutation format
────────────────────────
  Specify an amino acid substitution using single-letter codes and the
  1-based position in the Vif protein, e.g.:
    K22E  →  lysine at position 22 changed to glutamate
    R90K  →  arginine at position 90 changed to lysine
    *192R →  stop codon read-through at position 192

  Positions follow HXB2 Vif numbering by default.
"""

import argparse
import csv
import io
import json
import os
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

# ── Configuration ─────────────────────────────────────────────────────────────

BIOPROJECT   = "PRJNA506879"
BASE_DIR     = Path(__file__).parent
VIF_REF      = BASE_DIR / "vif_reference.fasta"
VIF_CONFIG   = BASE_DIR / "vif_reference.json"   # stores CDS offset within ref
OUT_DIR      = BASE_DIR / "output"
METADATA_CSV = OUT_DIR / "sample_metadata.csv"
FASTQ_DIR    = OUT_DIR / "fastq"
BAM_DIR      = OUT_DIR / "bam"

# HXB2 coordinates for Vif CDS + 200 bp flanking on each side
HXB2_ACCESSION = "K03455"
VIF_CDS_START   = 4587   # 1-based, inclusive
VIF_CDS_END     = 5165   # 1-based, inclusive (includes stop codon)
FLANK           = 200    # bp of flanking sequence around CDS in reference

DEFAULT_MIN_FREQ  = 0.01   # 1 % minimum allele frequency
DEFAULT_MIN_DEPTH = 20     # minimum read depth to consider a call reliable

# ── Genetic code ──────────────────────────────────────────────────────────────

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# ── Utility helpers ───────────────────────────────────────────────────────────

def run_cmd(cmd, capture=False, check=True):
    """Run a shell command and optionally capture its output."""
    kw = dict(capture_output=True, text=True) if capture else {}
    result = subprocess.run(cmd, **kw)
    if check and result.returncode != 0:
        print(f"\n[ERROR] Command failed (exit {result.returncode}):")
        print(f"  {' '.join(str(c) for c in cmd)}")
        if capture:
            print(result.stderr[-2000:])
        sys.exit(1)
    return result


def require_tool(name):
    """Exit with a helpful message if an external tool is not found."""
    if subprocess.run(["which", name], capture_output=True).returncode != 0:
        print(f"\n[ERROR] '{name}' not found in PATH.")
        hints = {
            "fasterq-dump": "  Install sra-toolkit: https://github.com/ncbi/sra-tools",
            "minimap2":     "  Install minimap2: conda install -c bioconda minimap2",
            "samtools":     "  Install samtools: conda install -c bioconda samtools",
        }
        print(hints.get(name, f"  Please install {name} and ensure it is on your PATH."))
        sys.exit(1)


def translate(nt_seq):
    """Translate a nucleotide sequence (must start at a codon boundary)."""
    aa = []
    for i in range(0, len(nt_seq) - 2, 3):
        codon = nt_seq[i:i + 3].upper()
        aa.append(CODON_TABLE.get(codon, "?"))
    return "".join(aa)


def parse_mutation(mutation_str):
    """Parse 'K22E' → (ref_aa='K', position=22, alt_aa='E')."""
    m = re.fullmatch(r'([A-Z*])(\d+)([A-Z*])', mutation_str.upper())
    if not m:
        sys.exit(
            f"[ERROR] Cannot parse mutation '{mutation_str}'.\n"
            "  Expected format: single-letter AA + position + single-letter AA, e.g. K22E"
        )
    return m.group(1), int(m.group(2)), m.group(3)


def read_fasta(path):
    """Read the first sequence from a FASTA file; return (header, sequence)."""
    header, seq = "", []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                header = line[1:]
            else:
                seq.append(line)
    return header, "".join(seq).upper()


def load_ref_config():
    """Return the CDS offset (bp) within vif_reference.fasta."""
    if VIF_CONFIG.exists():
        with open(VIF_CONFIG) as fh:
            return json.load(fh)
    # Default: assume reference starts at the CDS (no flanking)
    return {"cds_offset": 0, "flank": 0}


# ── Sample metadata extraction ────────────────────────────────────────────────

# Patterns for common HIV cell lines used in passage/evolution experiments
_CELL_LINE_PATS = [
    r"CEM[-_]?SS", r"CEM", r"Jurkat", r"HUT[-_]?78", r"MT[-_]?4",
    r"H9", r"PBMC", r"THP[-_]?1", r"U937", r"SupT1", r"Sup[-_]?T1",
    r"A3\.01", r"C8166",
]
_REPLICATE_PAT = re.compile(r"(?:rep(?:licate)?|[-_]R)[-_]?(\d+)", re.I)
_GENERATION_PAT = re.compile(
    r"(?:gen(?:eration)?|passage|p|G|wk|week)[-_]?(\d+)(?:[-_]|$)", re.I
)


def extract_sample_info(sample_name, lib_name="", extra=""):
    """
    Try to parse cell_line, replicate, and generation from free-text sample
    fields.  Returns ('unknown', '?', '?') for any field that cannot be parsed.
    """
    text = f"{sample_name} {lib_name} {extra}"

    cell_line = "unknown"
    for pat in _CELL_LINE_PATS:
        m = re.search(pat, text, re.I)
        if m:
            cell_line = m.group(0)
            break

    m = _REPLICATE_PAT.search(text)
    replicate = m.group(1) if m else "?"

    m = _GENERATION_PAT.search(text)
    generation = m.group(1) if m else "?"

    return cell_line, replicate, generation


# ── Step 1: fetch-ref ─────────────────────────────────────────────────────────

def cmd_fetch_ref(_args):
    """
    Download HXB2 Vif CDS (+ flanking) from NCBI and save as vif_reference.fasta.
    Saves a companion JSON with the CDS offset within the FASTA so that codon
    numbering is always relative to the start of the Vif ORF.
    """
    fetch_start = VIF_CDS_START - FLANK
    fetch_end   = VIF_CDS_END   + FLANK
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={HXB2_ACCESSION}&rettype=fasta&retmode=text"
        f"&seq_start={fetch_start}&seq_stop={fetch_end}"
    )
    print(f"[fetch-ref] Downloading HXB2 Vif region (nt {fetch_start}–{fetch_end}) from NCBI…")
    try:
        with urllib.request.urlopen(url, timeout=30) as resp:
            raw = resp.read().decode()
    except Exception as exc:
        sys.exit(f"[ERROR] NCBI fetch failed: {exc}\n  Check your internet connection.")

    # Re-header to make it explicit
    lines = raw.splitlines()
    new_header = (
        f">HXB2_Vif_region {HXB2_ACCESSION}:{fetch_start}-{fetch_end} "
        f"(CDS at offset {FLANK}, nt {VIF_CDS_START}-{VIF_CDS_END})"
    )
    seq_lines = [l for l in lines if not l.startswith(">")]
    fasta_out = "\n".join([new_header] + seq_lines) + "\n"

    VIF_REF.write_text(fasta_out)
    print(f"  Saved → {VIF_REF}")

    config = {"cds_offset": FLANK, "flank": FLANK,
              "hxb2_cds_start": VIF_CDS_START, "hxb2_cds_end": VIF_CDS_END}
    VIF_CONFIG.write_text(json.dumps(config, indent=2) + "\n")
    print(f"  Config → {VIF_CONFIG}")

    # Quick sanity check: does it translate to a recognisable Vif N-terminus?
    _, seq = read_fasta(VIF_REF)
    cds = seq[FLANK: FLANK + (VIF_CDS_END - VIF_CDS_START + 1)]
    aa = translate(cds)
    print(f"\n  Vif protein (first 20 aa): {aa[:20]}…")
    if not aa.startswith("M"):
        print("  [WARN] Vif CDS does not start with Met — check coordinates.")
    else:
        print("  [OK] Vif CDS starts with Met as expected.")


# ── Step 2: fetch-metadata ────────────────────────────────────────────────────

def cmd_fetch_metadata(_args):
    """Download SRA RunInfo for PRJNA506879 and build sample_metadata.csv."""
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    url = (
        "https://trace.ncbi.nlm.nih.gov/Traces/sra/sra.cgi"
        f"?save=efetch&db=sra&rettype=runinfo&term={BIOPROJECT}%5BBioProject%5D"
    )
    print(f"[fetch-metadata] Querying SRA for {BIOPROJECT}…")
    try:
        with urllib.request.urlopen(url, timeout=60) as resp:
            raw_csv = resp.read().decode()
    except Exception as exc:
        sys.exit(
            f"[ERROR] Could not reach NCBI SRA: {exc}\n"
            "  Alternatively, download the metadata manually:\n"
            f"  https://www.ncbi.nlm.nih.gov/Traces/study/?acc={BIOPROJECT}&format=runinfo\n"
            f"  Save it as {METADATA_CSV}"
        )

    reader = csv.DictReader(io.StringIO(raw_csv))
    rows = list(reader)
    if not rows:
        sys.exit(
            "[ERROR] No runs returned for this BioProject.\n"
            "  The data may not be public yet, or the BioProject UID may be wrong."
        )

    print(f"  Found {len(rows)} run(s)")

    fieldnames = [
        "run_id", "sample_name", "lib_name", "cell_line",
        "replicate", "generation", "library_strategy",
        "library_layout", "platform", "spots", "bases",
    ]
    with open(METADATA_CSV, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            run_id  = row.get("Run", "").strip()
            sname   = row.get("SampleName", "").strip()
            libname = row.get("LibraryName", "").strip()
            cell, rep, gen = extract_sample_info(sname, libname)
            writer.writerow({
                "run_id":            run_id,
                "sample_name":       sname,
                "lib_name":          libname,
                "cell_line":         cell,
                "replicate":         rep,
                "generation":        gen,
                "library_strategy":  row.get("LibraryStrategy", "").strip(),
                "library_layout":    row.get("LibraryLayout", "").strip(),
                "platform":          row.get("Platform", "").strip(),
                "spots":             row.get("spots", "").strip(),
                "bases":             row.get("bases", "").strip(),
            })

    print(f"\n  Saved → {METADATA_CSV}")
    _print_metadata_table()

    unknown = sum(1 for r in _load_metadata()
                  if r["cell_line"] == "unknown" or "?" in (r["replicate"], r["generation"]))
    if unknown:
        print(
            f"\n  [!] {unknown} sample(s) have unresolved cell_line / replicate / generation.\n"
            f"      Open {METADATA_CSV} and fill in the correct values before scanning."
        )


def _print_metadata_table():
    rows = _load_metadata()
    print(f"\n  {'RUN ID':12s}  {'CELL LINE':14s}  {'REP':4s}  {'GEN':4s}  SAMPLE NAME")
    print("  " + "-" * 70)
    for r in rows:
        print(
            f"  {r['run_id']:12s}  {r['cell_line']:14s}  "
            f"{r['replicate']:4s}  {r['generation']:4s}  {r['sample_name']}"
        )


def _load_metadata():
    if not METADATA_CSV.exists():
        sys.exit(
            f"[ERROR] {METADATA_CSV} not found.\n"
            "  Run 'fetch-metadata' first (or create the CSV manually)."
        )
    with open(METADATA_CSV) as fh:
        return list(csv.DictReader(fh))


def _filter_runs(metadata, run_ids_str):
    if run_ids_str:
        ids = {r.strip() for r in run_ids_str.split(",")}
        return [r for r in metadata if r["run_id"] in ids]
    return metadata


# ── Step 3: download ──────────────────────────────────────────────────────────

def cmd_download(args):
    """Download FASTQ files from SRA using fasterq-dump."""
    require_tool("fasterq-dump")
    FASTQ_DIR.mkdir(parents=True, exist_ok=True)

    metadata = _filter_runs(_load_metadata(), getattr(args, "run_ids", None))
    print(f"[download] {len(metadata)} sample(s) to fetch")

    for row in metadata:
        run_id = row["run_id"]
        existing = list(FASTQ_DIR.glob(f"{run_id}*.fastq"))
        if existing:
            print(f"  [skip] {run_id} — FASTQ already present")
            continue

        label = f"{row['cell_line']} rep{row['replicate']} gen{row['generation']}"
        print(f"\n  Downloading {run_id} ({label})…")
        run_cmd([
            "fasterq-dump", run_id,
            "--outdir", str(FASTQ_DIR),
            "--temp",   str(FASTQ_DIR),
            "--progress",
        ], check=False)   # fasterq-dump may warn but still succeed


# ── Step 4: align ─────────────────────────────────────────────────────────────

def cmd_align(args):
    """Align FASTQ reads to the Vif reference with minimap2, then sort/index."""
    require_tool("minimap2")
    require_tool("samtools")

    if not VIF_REF.exists():
        sys.exit(
            f"[ERROR] Reference FASTA not found: {VIF_REF}\n"
            "  Run 'fetch-ref' first."
        )

    BAM_DIR.mkdir(parents=True, exist_ok=True)
    metadata = _filter_runs(_load_metadata(), getattr(args, "run_ids", None))
    print(f"[align] {len(metadata)} sample(s) to align → {BAM_DIR}")

    for row in metadata:
        run_id = row["run_id"]
        bam    = BAM_DIR / f"{run_id}.bam"

        if bam.exists():
            print(f"  [skip] {run_id} — BAM already present")
            continue

        # Detect paired-end vs single-end FASTQ
        r1 = FASTQ_DIR / f"{run_id}_1.fastq"
        r2 = FASTQ_DIR / f"{run_id}_2.fastq"
        se = FASTQ_DIR / f"{run_id}.fastq"

        if r1.exists() and r2.exists():
            fastq_args, layout = [str(r1), str(r2)], "paired-end"
        elif se.exists():
            fastq_args, layout = [str(se)], "single-end"
        else:
            print(f"  [warn] {run_id} — no FASTQ found (run 'download' first)")
            continue

        label = f"{row['cell_line']} rep{row['replicate']} gen{row['generation']}"
        print(f"\n  Aligning {run_id} ({layout}, {label})…")

        # minimap2 → samtools sort pipeline
        mm2 = subprocess.Popen(
            ["minimap2", "-ax", "sr", "--secondary=no", str(VIF_REF)] + fastq_args,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
        )
        sort = subprocess.Popen(
            ["samtools", "sort", "-o", str(bam), "-"],
            stdin=mm2.stdout,
        )
        mm2.stdout.close()
        sort.communicate()

        if sort.returncode != 0:
            print(f"  [ERROR] Alignment / sort failed for {run_id}")
            bam.unlink(missing_ok=True)
            continue

        run_cmd(["samtools", "index", str(bam)])
        # Quick coverage check
        depth_res = run_cmd(
            ["samtools", "depth", "-a", str(bam)],
            capture=True, check=False
        )
        depths = [int(l.split()[2]) for l in depth_res.stdout.splitlines() if l]
        if depths:
            mean_depth = sum(depths) / len(depths)
            print(f"  → {bam}  (mean depth over Vif: {mean_depth:.0f}x)")
        else:
            print(f"  → {bam}  (no reads aligned to Vif reference)")


# ── Pileup parser ─────────────────────────────────────────────────────────────

def _parse_pileup_bases(bases_str, quals_str, min_bq=20):
    """
    Parse one line of samtools mpileup bases column.
    Returns {A: n, C: n, G: n, T: n, ref: n}.
    """
    counts = {"A": 0, "C": 0, "G": 0, "T": 0, "ref": 0}
    called = []   # list of (base_or_'ref', qual_char)
    i = 0
    while i < len(bases_str):
        ch = bases_str[i]
        if ch == "^":          # start-of-read marker (next char is mapQ)
            i += 2; continue
        if ch == "$":          # end-of-read marker
            i += 1; continue
        if ch in "+-":         # insertion / deletion length + sequence
            i += 1
            n = ""
            while i < len(bases_str) and bases_str[i].isdigit():
                n += bases_str[i]; i += 1
            i += int(n); continue
        if ch in ".,":         # match to forward / reverse reference strand
            called.append("ref")
        elif ch.upper() in "ACGTN":
            called.append(ch.upper())
        else:
            called.append(None)   # unknown character
        i += 1

    for base, q in zip(called, quals_str):
        if base is None:
            continue
        bq = ord(q) - 33
        if bq < min_bq:
            continue
        if base == "ref":
            counts["ref"] += 1
        elif base in counts:
            counts[base] += 1

    return counts


def _pileup_to_positions(bam_path, ref_path, min_bq=20):
    """
    Run samtools mpileup and return per-position counts.
    Returns dict { 0-based_pos : {A, C, G, T, ref, ref_base, depth} }
    """
    res = run_cmd(
        ["samtools", "mpileup", "-f", str(ref_path),
         "-Q", str(min_bq), "--no-BAQ", str(bam_path)],
        capture=True, check=False,
    )
    positions = {}
    for line in res.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        pos0     = int(parts[1]) - 1   # convert to 0-based
        ref_base = parts[2].upper()
        depth    = int(parts[3])
        counts   = _parse_pileup_bases(parts[4], parts[5], min_bq)
        counts["ref_base"] = ref_base
        counts["depth"]    = depth
        positions[pos0] = counts
    return positions


# ── Codon-level mutation detection ───────────────────────────────────────────

def _codon_nt_positions(aa_pos1, cds_offset):
    """0-based nt positions (in the reference FASTA) for a 1-based codon."""
    codon_start = cds_offset + (aa_pos1 - 1) * 3
    return codon_start, codon_start + 1, codon_start + 2


def _get_base_freq(pos_counts, base):
    """Fraction of reads at this position carrying `base` (ACGT or 'ref')."""
    depth = pos_counts.get("depth", 0)
    if depth == 0:
        return 0.0
    return pos_counts.get(base, 0) / depth


def detect_mutation_at_codon(pileup, aa_pos1, target_alt_aa, ref_seq, cds_offset, min_freq):
    """
    Check whether `target_alt_aa` is observed at codon `aa_pos1`.

    Strategy: for each of the three codon positions, record every alt base
    above `min_freq`, substitute it into the reference codon, and see whether
    it produces the target amino acid.  Reports the *maximum* observed
    frequency across all compatible single-nucleotide changes.

    Returns (ref_aa, detected, max_freq, min_depth_at_codon)
    """
    p0, p1, p2 = _codon_nt_positions(aa_pos1, cds_offset)

    ref_codon = "".join(ref_seq[p] for p in (p0, p1, p2))
    ref_aa    = CODON_TABLE.get(ref_codon, "?")

    max_freq  = 0.0
    min_depth = None

    for i, pos in enumerate((p0, p1, p2)):
        pc = pileup.get(pos)
        if pc is None:
            if min_depth is None:
                min_depth = 0
            continue

        d = pc.get("depth", 0)
        if min_depth is None or d < min_depth:
            min_depth = d

        ref_base = pc.get("ref_base", ref_seq[pos])

        for alt_base in "ACGT":
            if alt_base == ref_base:
                continue
            freq = _get_base_freq(pc, alt_base)
            if freq < min_freq:
                continue
            # What AA does this single nt change produce?
            codon_list    = list(ref_codon)
            codon_list[i] = alt_base
            alt_codon     = "".join(codon_list)
            alt_aa        = CODON_TABLE.get(alt_codon, "?")
            if alt_aa == target_alt_aa:
                max_freq = max(max_freq, freq)

    detected = max_freq >= min_freq
    return ref_aa, detected, max_freq, (min_depth or 0)


def all_variants_at_codon(pileup, aa_pos1, ref_seq, cds_offset, min_freq):
    """
    Return a dict of {alt_aa: max_freq} for all amino acid changes observed
    above min_freq at codon aa_pos1 (for informational output).
    """
    p0, p1, p2 = _codon_nt_positions(aa_pos1, cds_offset)
    ref_codon  = "".join(ref_seq[p] for p in (p0, p1, p2))
    ref_aa     = CODON_TABLE.get(ref_codon, "?")
    alt_freqs  = {}

    for i, pos in enumerate((p0, p1, p2)):
        pc = pileup.get(pos)
        if pc is None:
            continue
        d        = pc.get("depth", 0)
        ref_base = pc.get("ref_base", ref_seq[pos])
        for alt_base in "ACGT":
            if alt_base == ref_base:
                continue
            freq = _get_base_freq(pc, alt_base)
            if freq < min_freq:
                continue
            codon_list    = list(ref_codon)
            codon_list[i] = alt_base
            alt_aa        = CODON_TABLE.get("".join(codon_list), "?")
            if alt_aa != ref_aa:
                alt_freqs[alt_aa] = max(alt_freqs.get(alt_aa, 0.0), freq)

    return ref_aa, alt_freqs


# ── Step 5: scan ──────────────────────────────────────────────────────────────

def cmd_scan(args):
    """Scan all aligned BAMs for the specified Vif mutation."""
    require_tool("samtools")

    if not VIF_REF.exists():
        sys.exit(f"[ERROR] Reference not found: {VIF_REF}\n  Run 'fetch-ref' first.")

    ref_aa_arg, aa_pos, alt_aa_arg = parse_mutation(args.mutation)
    min_freq  = args.min_freq
    min_depth = args.min_depth

    cfg       = load_ref_config()
    cds_offset = cfg["cds_offset"]

    _, ref_seq = read_fasta(VIF_REF)

    # Verify reference amino acid at this position
    p0, p1, p2 = _codon_nt_positions(aa_pos, cds_offset)
    if max(p0, p1, p2) >= len(ref_seq):
        sys.exit(
            f"[ERROR] Codon position {aa_pos} is outside the reference sequence "
            f"({len(ref_seq)} nt total, CDS offset {cds_offset})."
        )
    ref_codon      = "".join(ref_seq[p] for p in (p0, p1, p2))
    ref_aa_actual  = CODON_TABLE.get(ref_codon, "?")

    print(f"\n{'═'*62}")
    print(f"  Scanning for Vif mutation: {args.mutation}")
    print(f"  Reference codon {aa_pos}: {ref_codon} → {ref_aa_actual}")
    if ref_aa_actual != ref_aa_arg:
        print(
            f"  [WARN] Reference AA at position {aa_pos} is '{ref_aa_actual}', "
            f"not '{ref_aa_arg}' as specified."
        )
    print(f"  Looking for:  {alt_aa_arg}")
    print(f"  Min allele frequency: {min_freq:.1%}  |  Min depth: {min_depth}x")
    print(f"{'═'*62}\n")

    metadata    = _load_metadata()
    found       = []
    not_found   = []
    low_depth   = []
    missing_bam = []

    for row in metadata:
        run_id = row["run_id"]
        bam    = BAM_DIR / f"{run_id}.bam"
        label  = (
            f"{row['cell_line']:14s}  rep {row['replicate']:3s}  "
            f"gen {row['generation']:3s}"
        )

        if not bam.exists():
            missing_bam.append((run_id, label))
            print(f"  {run_id}  {label}  [no BAM — run 'align' first]")
            continue

        print(f"  {run_id}  {label}  ", end="", flush=True)
        pileup = _pileup_to_positions(bam, VIF_REF)

        ref_aa_at, detected, freq, depth = detect_mutation_at_codon(
            pileup, aa_pos, alt_aa_arg, ref_seq, cds_offset, min_freq
        )
        _, other_alts = all_variants_at_codon(
            pileup, aa_pos, ref_seq, cds_offset, min_freq
        )

        if depth < min_depth:
            low_depth.append((run_id, label, depth))
            print(f"⚠  depth {depth}x < {min_depth}x minimum")
            continue

        if detected:
            found.append((run_id, label, freq, depth, row))
            print(f"✓  {alt_aa_arg} DETECTED  freq={freq:.1%}  depth={depth}x")
        else:
            alts_str = ", ".join(
                f"{aa} {f:.1%}" for aa, f in sorted(other_alts.items(), key=lambda x: -x[1])
            ) if other_alts else "none above threshold"
            not_found.append((run_id, label, other_alts, depth, row))
            print(f"–  not found  (other alts: {alts_str})  depth={depth}x")

    # ── Summary report ────────────────────────────────────────────────────────
    n_total = len(metadata)
    print(f"\n{'═'*62}")
    print(f"SUMMARY:  Vif {args.mutation}")
    print(f"{'═'*62}")

    if found:
        print(f"\n  DETECTED in {len(found)} / {n_total} samples:\n")
        for run_id, label, freq, depth, row in sorted(found, key=lambda x: -x[2]):
            print(
                f"    {run_id}  {label}  "
                f"freq={freq:.1%}  depth={depth}x  "
                f"[{row['sample_name']}]"
            )
    else:
        print(f"\n  NOT detected in any of {n_total} samples.")

    if not_found:
        print(f"\n  Absent in {len(not_found)} samples:")
        for run_id, label, other_alts, depth, row in not_found:
            top = (
                max(other_alts.items(), key=lambda x: x[1])
                if other_alts else None
            )
            top_str = f"  top alt: {top[0]} {top[1]:.1%}" if top else ""
            print(f"    {run_id}  {label}{top_str}")

    if low_depth:
        print(f"\n  ⚠  Insufficient depth (<{min_depth}x) in {len(low_depth)} samples:")
        for run_id, label, depth in low_depth:
            print(f"    {run_id}  {label}  depth={depth}x")

    if missing_bam:
        print(f"\n  ?  No BAM for {len(missing_bam)} samples (run 'align' first):")
        for run_id, label in missing_bam:
            print(f"    {run_id}  {label}")

    print()


# ── run-all ───────────────────────────────────────────────────────────────────

def cmd_run_all(args):
    """Fetch reference, metadata, download, align, then scan — all in one go."""
    cmd_fetch_ref(args)
    cmd_fetch_metadata(args)
    cmd_download(args)
    cmd_align(args)
    cmd_scan(args)


# ── CLI ───────────────────────────────────────────────────────────────────────

def main():
    p = argparse.ArgumentParser(
        description="Scan PRJNA506879 NGS data for Vif mutations",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    sub.add_parser(
        "fetch-ref",
        help="Download HXB2 Vif reference sequence from NCBI",
    )

    sub.add_parser(
        "fetch-metadata",
        help="Download SRA run metadata from NCBI and build sample_metadata.csv",
    )

    dl = sub.add_parser("download", help="Download FASTQs via fasterq-dump")
    dl.add_argument("--run-ids", metavar="SRR1,SRR2",
                    help="Comma-separated SRR IDs to download (default: all)")

    al = sub.add_parser("align", help="Align reads to Vif reference with minimap2")
    al.add_argument("--run-ids", metavar="SRR1,SRR2",
                    help="Comma-separated SRR IDs to align (default: all)")

    sc = sub.add_parser("scan", help="Scan aligned BAMs for a Vif mutation")
    sc.add_argument("--mutation", required=True, metavar="e.g. K22E",
                    help="Amino acid mutation to search for (position in Vif protein)")
    sc.add_argument("--min-freq", type=float, default=DEFAULT_MIN_FREQ,
                    metavar="FLOAT",
                    help=f"Minimum allele frequency to call detected (default: {DEFAULT_MIN_FREQ})")
    sc.add_argument("--min-depth", type=int, default=DEFAULT_MIN_DEPTH,
                    metavar="INT",
                    help=f"Minimum read depth at position (default: {DEFAULT_MIN_DEPTH})")

    ra = sub.add_parser("run-all", help="Run the full pipeline end-to-end")
    ra.add_argument("--mutation", required=True, metavar="e.g. K22E",
                    help="Amino acid mutation to search for")
    ra.add_argument("--run-ids", metavar="SRR1,SRR2",
                    help="Comma-separated SRR IDs (default: all)")
    ra.add_argument("--min-freq", type=float, default=DEFAULT_MIN_FREQ)
    ra.add_argument("--min-depth", type=int, default=DEFAULT_MIN_DEPTH)

    args = p.parse_args()
    dispatch = {
        "fetch-ref":      cmd_fetch_ref,
        "fetch-metadata": cmd_fetch_metadata,
        "download":       cmd_download,
        "align":          cmd_align,
        "scan":           cmd_scan,
        "run-all":        cmd_run_all,
    }
    dispatch[args.command](args)


if __name__ == "__main__":
    main()
