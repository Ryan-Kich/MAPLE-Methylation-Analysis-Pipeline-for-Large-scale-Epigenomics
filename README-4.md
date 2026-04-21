# MAPLE
**M**ethylation **A**nalysis **P**ipeline for **L**arge-scale **E**pigenomics

A collection of scripts for genome-wide DNA methylation analysis in bacteria, including differential methylation testing between phenotypic groups, multiple sequence alignment visualization, and pan-genome integration.

The pipeline identifies differentially methylated genes (DMGs) and differentially methylated positions (DMPs) across bacterial strains using Oxford Nanopore Technology (ONT) long-read sequencing data processed with [Dorado](https://github.com/nanoporetech/dorado) and [MicrobeMod](https://github.com/bact/microbemod).

---

## Pipeline Overview

```
Raw assemblies (.fasta)
        │
        ├──► Prokka (genome annotation)
        │           │
        │           └──► Panaroo (pan-genome / orthogroup inference)
        │
        ├──► extract_all_cds.sh (CDS coordinate table)
        │
        ├──► Methylation TSVs (from Dorado + MicrobeMod)
        │
        ▼
differential_methylation.R
        │
        ├──► DMG_results.csv        (gene-level differential methylation)
        └──► DMP_results.csv        (position-level differential methylation)

gene_alignment.R                    (visualize any gene of interest)
        └──► <gene>_alignment.pdf
```

---

## Scripts

| Script | Language | Purpose |
|--------|----------|---------|
| `extract_all_cds.sh` | Bash/AWK | Extract CDS coordinates from GBK files into a flat CSV |
| `differential_methylation.R` | R | Genome-wide DMG and DMP analysis |
| `gene_alignment.R` | R | Annotated multiple sequence alignment figure for a single gene |

---

## Required Inputs

### 1. Genome assemblies (FASTA)
One FASTA file per strain. These should be polished assemblies — the pipeline was developed using Medaka-polished ONT assemblies but any high-quality assembly will work.

### 2. Methylation TSV files
One TSV per strain produced by running Dorado basecalling followed by MicrobeMod. Each file should contain at minimum the columns:

| Column | Description |
|--------|-------------|
| `Contig` | Contig/chromosome name (must match assembly FASTA headers) |
| `Position` | 1-based genomic position |
| `Modification` | Modification type (e.g. `6mA`, `5mC`) |
| `Strand` | `+` or `-` |
| `Percent_modified` | Fraction of reads supporting modification (0–100) |

**How to obtain:** Basecall with Dorado using a methylation-aware model (e.g. `dna_r10.4.1_e8.2_400bps_sup@v4.3.0` with `--modified-bases 5mCG_5hmCG` or equivalent), then run MicrobeMod on the resulting BAM file.

### 3. Sample metadata CSV
A CSV with one row per strain and at minimum these columns:

```
Sample, Group
strain_001, phenotype1
strain_002, phenotype2
```

The group column defines the two phenotypes to be compared (e.g. pathogenic vs non-pathogenic, treatment vs control). Column names are flexible — the scripts detect them automatically.

> **Note:** MAPLE currently supports binary group comparisons (two phenotypes). Multi-group comparisons are not yet implemented.

### 4. Prokka annotation (GFF files)
Required by `differential_methylation.R` for gene interval coordinates. Generate with `run_prokka.sh` (see below) or provide pre-existing Prokka GFF files.

### 5. Panaroo pan-genome results
Required by `differential_methylation.R` for orthogroup assignments. Specifically the file `gene_presence_absence.csv` from a completed Panaroo run. See the **Step-by-step** section for how to generate this.

---

## Step-by-step

### Step 1 — Extract CDS coordinates from GBK files

If you have PGAP-annotated GBK files and want a flat CDS table for use with `gene_alignment.R`:

```bash
bash extract_all_cds.sh
```

Edit the two path variables at the top of the script before running:
```bash
GBK_DIR="/path/to/gbk_files"
OUTPUT="all_cds.csv"
```

**Output:** `all_cds.csv` with columns `sample_id, gene, locus_tag, start, end, strand, length_bp, product`.

---

### Step 2 — Build pan-genome with Panaroo

Collect all GFF files into a single directory, then run Panaroo:

```bash
find /path/to/prokka_output -name "*.gff" -exec cp {} /path/to/gff_flat/ \;

panaroo \
    -i /path/to/gff_flat/*.gff \
    -o panaroo_results/ \
    --clean-mode strict \
    --remove-invalid-genes \
    -t 16
```

**Key output:** `panaroo_results/gene_presence_absence.csv` — this maps each orthogroup to locus tags across all strains and is required by `differential_methylation.R`.

---

### Step 3 — Differential methylation analysis

```bash
Rscript differential_methylation.R
```

Edit the variables at the top of the script:

```r
METADATA_FILE  <- "sample_metadata.csv"
PANAROO_FILE   <- "panaroo_results/gene_presence_absence.csv"
PROKKA_DIR     <- "/path/to/prokka_output"
FASTA_DIR      <- "/path/to/assemblies"
METHYL_DIR     <- "/path/to/methylation_tsvs"
METHYL_PATTERN <- "\\.methylated_sites\\.microbemod\\.tsv$"
FASTA_PATTERN  <- "\\.fasta$"

# Define the two phenotype groups (must match values in your metadata group column)
GROUP1_NAME <- c("phenotype1")   # e.g. c("pathogenic", "virulent")
GROUP2_NAME <- c("phenotype2")   # e.g. c("commensal", "avirulent")
```

**Key parameters:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `CORE_THRESHOLD` | 0.85 | Min fraction of strains an orthogroup must be present in to be tested |
| `DMP_METHYL_THRESH` | 0.63 | Min fraction of one group methylated at a position to run Fisher test |
| `DMP_SHIFT_WINDOW` | 0 | Positional tolerance (bp) when assigning methylation to alignment columns |
| `DMP_SIG_Q` | 0.05 | BH-corrected p-value threshold for DMP output |
| `BATCH_SIZE` | 100 | Orthogroups processed per checkpoint batch |

**Outputs:**
- `DMG_results.csv` — Wilcoxon test results per orthogroup comparing methylation count and density in the CDS body, with per-subgroup means and a consistency flag
- `DMP_results.csv` — Fisher's exact test results per upstream alignment column, for 6mA and 5mC independently

The script uses **checkpointing** — if interrupted, delete the `checkpoints/` directory only if you have changed analysis parameters. Otherwise resubmit and it will resume from where it left off.

---

### Step 4 — Visualize a gene of interest

```bash
Rscript gene_alignment.R
```

Edit the variables at the top:

```r
GENE_NAME     <- "geneX"        # must match 'gene' column in all_cds.csv
CDS_FILE      <- "all_cds.csv"
METADATA_FILE <- "sample_metadata.csv"
FASTA_DIR     <- "/path/to/assemblies"
METHYL_DIR    <- "/path/to/methylation_tsvs"

# Optional promoter motif highlighting (set to "" to disable)
MOTIF_MINUS10 <- "NNNNNNNN"
MOTIF_MINUS35 <- "NNNNNN"
```

**Output:** `<gene>_alignment.pdf` — multi-page PDF showing the multiple sequence alignment of 200bp upstream + full gene body across all strains, with SNP positions highlighted in red, methylation sites marked per strain, promoter motifs shaded, and the ATG start codon boxed.

---

## Dependencies

### R packages
Install with BiocManager and CRAN:
```r
install.packages(c("dplyr", "readr", "stringr", "ggplot2",
                   "tidyr", "purrr", "ggnewscale"))

BiocManager::install(c("Biostrings", "DECIPHER", "IRanges"))
```



### External tools
- [Prokka](https://github.com/tseemann/prokka) `>= 1.14`
- [Panaroo](https://github.com/gtonkinhill/panaroo) `>= 1.3`
- [Dorado](https://github.com/nanoporetech/dorado) (for methylation calling)
- [MicrobeMod](https://github.com/bact/microbemod) (for methylation TSV generation)

### Conda environment (recommended)
```bash
# Prokka
conda create -n prokka -c bioconda -c conda-forge prokka
conda activate prokka

# Panaroo
conda create -n panaroo -c bioconda -c conda-forge panaroo
conda activate panaroo

# R dependencies
mamba create -n r-env -c conda-forge r-base r-dplyr r-readr \
    r-stringr r-ggplot2 r-tidyr r-purrr r-ggnewscale
conda activate r-env
# Then install Bioconductor packages from within R
```

---

## Computational requirements

Resource requirements scale primarily with the number of strains and the size of the core pan-genome.

| Step | CPUs | RAM | Typical runtime (40 strains) |
|------|------|-----|------------------------------|
| Prokka (per strain) | 4 | 4 GB | 5–15 min |
| Panaroo | 8–16 | 16 GB | 5–30 min |
| `differential_methylation.R` — DMG | 1 | 8 GB | < 5 min |
| `differential_methylation.R` — DMP alignments | 1 | 16–32 GB | 3–6 hours |
| `gene_alignment.R` (single gene) | 1 | 4 GB | 1–5 min |

The DMP alignment step is the bottleneck — DECIPHER aligns sequences for each core orthogroup sequentially. The script uses **checkpointing**: results are saved in batches to a `checkpoints/` directory so the job can be interrupted and resubmitted without restarting from scratch. Delete `checkpoints/` only if you change analysis parameters and need to recompute.

---

## Output file descriptions

### DMG_results.csv

| Column | Description |
|--------|-------------|
| `orthogroup` | Panaroo orthogroup name |
| `annotation` | Functional annotation |
| `n_group1 / n_group2` | Number of strains per group with this orthogroup |
| `mean_count_group1/group2` | Mean methylated site count in CDS per group |
| `mean_density_group1/group2` | Mean methylation density (sites/bp) per group |
| `log2fc_count/density` | Log2 fold change (positive = higher in group 1) |
| `p_count / q_count` | Wilcoxon p-value and BH-corrected q-value for count |
| `p_density / q_density` | Wilcoxon p-value and BH-corrected q-value for density |
| `group_consistent` | TRUE if effect direction is consistent across all subgroups within each phenotype |
| `group_direction` | "Group1 > Group2", "Group2 > Group1", or "inconsistent" |

### DMP_results.csv

| Column | Description |
|--------|-------------|
| `mod_type` | Modification type tested (`6mA` or `5mC`) |
| `orthogroup` | Orthogroup the position belongs to |
| `aln_col` | Alignment column index |
| `pos_rel_atg` | Position relative to ATG (negative = upstream) |
| `frac_group1 / frac_group2` | Fraction of strains methylated at this position per group |
| `direction` | Which group has higher methylation |
| `p_value / q_value` | Fisher's exact test p-value and BH-corrected q-value |

---

## Citation

If you use this pipeline in your research, please cite the underlying tools:

- **Prokka:** Seemann T. (2014) *Bioinformatics* 30(14):2068-9
- **Panaroo:** Tonkin-Hill G. et al. (2020) *Genome Biology* 21:180
- **DECIPHER:** Wright ES. (2016) *Journal of Statistical Software* 71(1):1-33
- **Dorado:** Oxford Nanopore Technologies (https://github.com/nanoporetech/dorado)
