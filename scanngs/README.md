# scan_vif_mutations

Scan NGS files from [NCBI BioProject PRJNA506879](https://www.ncbi.nlm.nih.gov/sra?linkname=bioproject_sra_all&from_uid=506879) for mutations that arose in Vif.
Each result is linked to its **cell line**, **replicate**, and **generation** so you can immediately see whether a mutation is a consistent adaptive event or a one-off.

---

## Dependencies

### External tools (must be on your PATH)

| Tool | Install |
|------|---------|
| [sra-toolkit](https://github.com/ncbi/sra-tools) (`fasterq-dump`) | `conda install -c bioconda sra-tools` |
| [minimap2](https://github.com/lh3/minimap2) | `conda install -c bioconda minimap2` |
| [samtools](https://www.htslib.org/) | `conda install -c bioconda samtools` |

### Python packages

```bash
pip install -r requirements.txt
```

---

## Workflow

### Step 1 — Download the HXB2 Vif reference from NCBI

```bash
python scan_vif_mutations.py fetch-ref
```

This fetches Vif CDS ± 200 bp of flanking sequence from HXB2 (K03455) and
saves it as `vif_reference.fasta`.  A companion `vif_reference.json` records
the CDS offset within the FASTA so codon numbering is always correct.

### Step 2 — Download sample metadata

```bash
python scan_vif_mutations.py fetch-metadata
```

Queries the NCBI SRA RunInfo table for PRJNA506879 and writes
`output/sample_metadata.csv` with one row per SRA run, including inferred
`cell_line`, `replicate`, and `generation` columns.

> **Important:** The script tries to extract cell line / replicate / generation
> from the SRA sample names using common naming conventions.
> Open `output/sample_metadata.csv` and verify the values — fill in any `?`
> fields manually before scanning.

### Step 3 — Download FASTQ files

```bash
# All samples
python scan_vif_mutations.py download

# Specific runs only
python scan_vif_mutations.py download --run-ids SRR7654321,SRR7654322
```

FASTQs are saved to `output/fastq/`.  Paired-end and single-end data are
both handled automatically.

### Step 4 — Align reads to the Vif reference

```bash
python scan_vif_mutations.py align
```

Aligns each FASTQ to `vif_reference.fasta` with minimap2 (`-ax sr`),
sorts with samtools, and indexes.  BAMs land in `output/bam/`.
Mean depth over the Vif region is printed for each sample.

### Step 5 — Scan for a mutation

```bash
python scan_vif_mutations.py scan --mutation K22E
```

For every aligned BAM the script:
1. Runs `samtools mpileup` to get per-position base counts.
2. Evaluates all single-nucleotide changes at the three positions of the
   target codon.
3. Reports whether the specified amino acid substitution is present at or
   above the minimum allele frequency.

**Example output:**

```
══════════════════════════════════════════════════════════════
  Scanning for Vif mutation: K22E
  Reference codon 22: AAA → K
  Looking for:  E
  Min allele frequency: 1.0%  |  Min depth: 20x
══════════════════════════════════════════════════════════════

  SRR7654321  CEM-SS          rep 1  gen 10  ✓  E DETECTED  freq=89.3%  depth=412x
  SRR7654322  CEM-SS          rep 2  gen 10  ✓  E DETECTED  freq=91.7%  depth=388x
  SRR7654323  CEM-SS          rep 1  gen  5  –  not found  (other alts: none above threshold)  depth=350x
  SRR7654324  HUT78           rep 1  gen 10  –  not found  (other alts: D 0.3%)  depth=295x

══════════════════════════════════════════════════════════════
SUMMARY:  Vif K22E
══════════════════════════════════════════════════════════════

  DETECTED in 2 / 4 samples:

    SRR7654322  CEM-SS  rep   2  gen  10  freq=91.7%  depth=388x
    SRR7654321  CEM-SS  rep   1  gen  10  freq=89.3%  depth=412x

  Absent in 2 samples:
    SRR7654323  CEM-SS  rep   1  gen   5
    SRR7654324  HUT78   rep   1  gen  10
```

### Run everything at once

```bash
python scan_vif_mutations.py run-all --mutation K22E
```

---

## Options

| Flag | Default | Description |
|------|---------|-------------|
| `--mutation` | *(required for scan)* | Vif amino acid change, e.g. `K22E`, `R90K` |
| `--min-freq` | `0.01` (1%) | Minimum allele frequency to call a mutation present |
| `--min-depth` | `20` | Minimum read depth at the codon; samples below this threshold are flagged |
| `--run-ids` | all | Comma-separated SRR accessions to process |

---

## Mutation format

Specify mutations using single-letter amino acid codes and the **1-based
position in the Vif protein** (HXB2 numbering by default):

```
K22E   → Lys→Glu at position 22
R90K   → Arg→Lys at position 90
*192R  → stop-codon read-through at position 192
```

Positions refer to HXB2 Vif.  If the study you are comparing against uses a
different reference strain (e.g. NL4-3), check whether the position numbers
differ and adjust accordingly.

---

## Output files

```
output/
├── sample_metadata.csv   # SRR → cell line / replicate / generation
├── fastq/                # Downloaded FASTQ files
└── bam/                  # Aligned, sorted, indexed BAM files
```

---

## Troubleshooting

**`cell_line` / `replicate` / `generation` columns show `unknown` or `?`**
The script parses these fields from SRA sample names automatically, but naming
conventions vary between studies.  Open `output/sample_metadata.csv` and fill
in the correct values manually.

**Low or zero depth on the Vif region**
If the library was whole-genome sequencing rather than Vif amplicon sequencing,
depth on Vif may be lower.  Decrease `--min-depth` accordingly, or filter BAMs
to Vif-overlapping reads with `samtools view -b <bam> <contig>`.

**`fasterq-dump` is slow**
Use `--run-ids` to process one sample at a time, or run multiple downloads in
parallel in separate terminals.
