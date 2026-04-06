# Site-Level Analyses (Clean CLI)


## Install
```bash
pip install pandas numpy scipy statsmodels matplotlib
```

## Typical Run

1) **Prepare** (background → filtered codoncounts → pooled-pre tables)
```bash
python sitelevelanalyses.py prepare
```

2) **Enrich** (build `counts_df.csv`, `enrich_df.csv`)
```bash
python sitelevelanalyses.py enrich
```

3) **Replicate QC** (codon- and site-level correlation grids + sign agreement as PDFs)
```bash
python sitelevelanalyses.py replicate-qc
```

4) **Site stats** (per-site Wilcoxon vs global median + BH-FDR; replicate-consistent lists)
```bash
python sitelevelanalyses.py site-stats
```

5) **Conservation overlays** (median site enrichment vs %identity / Shannon entropy)
```bash
python sitelevelanalyses.py conservation --alignment subtype_ref_protein.fasta --mode overlay
```

6) **Cross-strain** (LAI vs 1203 site medians; highlight |Δmedian| ≥ 1.5 + scatter plot)
```bash
python sitelevelanalyses.py cross-strain
```

### Inputs expected
- `consensuseachUMI/filtered/*_codoncounts.csv`
- `LAIvariantproportions_with_wildtype.csv`, `1203variantproportions_with_wildtype.csv`
- (for conservation) `subtype_ref_protein.fasta`

### Outputs (high level)
- `qc_outputs/background_thresholds.csv`
- `consensuseachUMI/filteredcodoncounts/` filtered per-replicate + pooled-pre CSVs
- `counts_df.csv`, `enrich_df.csv`
- `figures/*.pdf` (codon- and site-level QC scatter grids, site-median comparison)
- `site_significance_full.csv`, `replicate_consistent_BH_calls.csv`
- `supplementary/*.svg` (conservation overlays)

## Notes
- **Background thresholding** uses sites from **both** unmutagenized flanks: 5' end
  (sites 1–11) and 3' end (sites 116–122). The mutagenized region (sites 12–115) is
  what appears in filtered outputs.
- **Pooled PRE merging** applies a cross-replicate consensus filter: non-WT,
  non-designed codons must exceed the per-sample background threshold in ≥2 replicates
  to be retained, preventing singleton observations from surviving the merge.
- **WT-centered enrichment**: `log_enrichment_ratio` = log₂(mut_ratio / wt_ratio) and
  is already WT-centered. There is no separate `log2_enrichment_relWT` column.
- **Cross-strain comparison** uses a descriptive |Δmedian| ≥ 1.5 threshold rather than
  a formal Mann–Whitney test. Sites are colored by direction (green = less constrained
  in LAI, magenta = less constrained in 1203) and triangle markers indicate positions
  where the two strains differ in WT amino acid.
- WT centering is applied by default: set `USE_WT_CENTERING = False` in the script for
  raw log enrichment.
- The pipeline assumes replicate file names like `preLAIR1`, `postLAIR2`, etc., and
  creates pooled `mergedpreLAI/1203` tables.
- Figures use a non-interactive backend (`Agg`) so everything runs headless.

## License
MIT © 2025 Caroline Langley

