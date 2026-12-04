# *MYBPC3* Transcriptomic, Splicing, and AlphaGenome Analysis (HCM)

Reproducible pipeline for differential gene expression, variant-stratified alternative splicing analysis, and genomic regulatory impact prediction (*AlphaGenome*) in hypertrophic cardiomyopathy (HCM) samples carrying **MYBPC3** variants versus controls.

---

## Workflow Overview

```mermaid
flowchart LR
    %% ---------- 1. Splicing ----------
    subgraph SPL["1 · Variant-level splicing"]
        direction LR
        FASTQ[("Paired-end FASTQ")]
        STAR["run_star.sh<br/><i>src/alignment/</i>"]
        BAM[("BAM / BAI")]
        RMATS["run_rmats_by_variant.sh<br/><i>src/splicing/</i>"]
        SASHIMI["run_sashimi_by_variant.sh<br/><i>src/splicing/</i>"]
        FILTER["filter_by_locus.py<br/><i>src/splicing/</i>"]
        SPL_OUT[/"Locus tables + merged Sashimi PDFs"/]

        FASTQ --> STAR --> BAM
        BAM --> RMATS
        BAM --> SASHIMI
        RMATS --> SASHIMI
        RMATS --> FILTER
        SASHIMI --> FILTER
        FILTER --> SPL_OUT
    end

    %% ---------- 2. RNA-seq ----------
    subgraph RNA["2 · Differential expression"]
        direction LR
        COUNTS[("Count matrices + metadata")]
        DESEQ1["deseq2_hcm_vs_control.Rmd<br/><i>src/rnaseq/</i>"]
        DESEQ2["deseq2_truncating_vs_nontrunc.Rmd<br/><i>src/rnaseq/</i>"]
        DEGS[/"results/rnaseq/tables/*.csv<br/>+ figures"/]
        ENRICH["functional_enrichment.ipynb<br/><i>notebooks/</i>"]
        ENR_OUT[/"results/rnaseq/enrichment/"/]

        COUNTS --> DESEQ1 & DESEQ2
        DESEQ1 & DESEQ2 --> DEGS --> ENRICH --> ENR_OUT
    end

    %% ---------- 3. AlphaGenome ----------
    subgraph AG["3 · AlphaGenome predictions"]
        direction LR
        AG_CFG[("config/alphagenome_variants.json<br/>+ references/MYBPC3.gtf")]
        AG_PRED["alphagenome_predictions.ipynb<br/><i>notebooks/</i>"]
        AG_PLOT["alphagenome_plots.ipynb<br/><i>notebooks/</i>"]
        AG_SCORES[/"results/alphagenome/splicing_scores.csv"/]
        AG_PDF[/"results/alphagenome/figures_pdf/*.pdf"/]

        AG_CFG --> AG_PRED --> AG_SCORES
        AG_CFG --> AG_PLOT --> AG_PDF
    end

    classDef priv stroke-dasharray:5 5,stroke:#888,fill:#f4f4f4,color:#333
    classDef script fill:#e8f1ff,stroke:#4a78c2,color:#1a1a1a
    classDef out fill:#e8f7e8,stroke:#4a9a4a,color:#1a1a1a

    class FASTQ,BAM,COUNTS priv
    class STAR,RMATS,SASHIMI,FILTER,DESEQ1,DESEQ2,ENRICH,AG_PRED,AG_PLOT script
    class SPL_OUT,DEGS,ENR_OUT,AG_SCORES,AG_PDF out
```

**Legend:** dashed grey = private data (not in the repo) · blue = script/notebook · green = output.

---

## Repository Structure

```text
.
├── .env.example                           # Environment variables template
├── .gitattributes                         # LF normalization and RMarkdown language detection
├── .gitignore
├── README.md
├── requirements.txt                       # Python dependencies (notebooks and locus filtering)
├── environment_rmats.yml                  # Conda environment for rMATS, Sashimi, STAR, and samtools
├── config/
│   ├── variants_mybpc3.json               # Public MYBPC3 variant metadata (GRCh38, HGVS, design)
│   ├── alphagenome_variants.json          # Variant coordinates and plotting parameters (17 variants)
│   ├── samples_metadata.example.tsv       # Clinical metadata template for DESeq2
│   ├── variant_samples.example.json       # Template for private variant-to-sample mapping
│   ├── prioritized_controls.example.txt   # Template for prioritized control BAM list
│   ├── bam_variant.example.txt            # Template for per-variant BAM cohort lists
│   └── private/                           # [IGNORED] Local cohort and control BAM lists
├── src/
│   ├── alignment/
│   │   └── run_star.sh                    # Paired-end STAR alignment + samtools indexing
│   ├── splicing/
│   │   ├── run_rmats_by_variant.sh        # Balanced per-variant rMATS execution
│   │   ├── run_sashimi_by_variant.sh      # Sashimi plot generation for significant events (FDR <= 0.05)
│   │   └── filter_by_locus.py             # Variant-locus filtering (±1.5 kb) with CLI interface
│   └── rnaseq/
│       ├── install_packages.R             # CRAN and Bioconductor package installer
│       ├── deseq2_hcm_vs_control.Rmd      # Differential expression analysis: HCM vs Control
│       └── deseq2_truncating_vs_nontrunc.Rmd # Differential expression: Truncating vs Non-Truncating
├── notebooks/
│   ├── functional_enrichment.ipynb        # Functional enrichment analysis (Enrichr / gseapy)
│   ├── alphagenome_predictions.ipynb      # AlphaGenome splicing variant impact scoring
│   └── alphagenome_plots.ipynb            # AlphaGenome predicted tracks and Sashimi plots
├── references/
│   └── MYBPC3.gtf                         # GENCODE v38 MYBPC3 gene annotation (ready for AlphaGenome & rMATS)
├── data/                                  # [IGNORED] BAM/BAI files, count matrices, clinical metadata
├── results/                               # [IGNORED] Generated tables, figures, HTML reports, PDFs
├── logs/                                  # [IGNORED] Execution logs
└── archive/                               # [IGNORED] Local deliverables and legacy files
```

---

## Requirements & Installation

### 1. Python Environment (Notebooks and Locus Filtering)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Conda Environment for Alignment and Splicing

```bash
conda env create -f environment_rmats.yml
conda activate rmats
```

### 3. R Packages (DESeq2 and Visualization)

```bash
Rscript src/rnaseq/install_packages.R
```

---

## Initial Setup (`.env` and Private Data)

1. Create your `.env` file from the template (shell scripts load it automatically and notebooks use `python-dotenv`):

```bash
cp .env.example .env
```

2. Edit `.env` with your local paths and API key:
   - `ALPHAGENOME_API_KEY`: API key for `notebooks/alphagenome_*.ipynb`.
   - `GENCODE_GTF_PATH`: defaults to the bundled `references/MYBPC3.gtf` (verified compatible with AlphaGenome with no extra downloads); optionally point to a full GENCODE v38 GTF.
   - `STAR_GENOME_DIR` and `RAW_FASTQ_DIR`: STAR genome index and raw FASTQ directory (for `run_star.sh`).
   - `RMATS_CONDA_ENV` / `SASHIMI_CONDA_ENV`: path to Conda environment if not already active in `PATH`.
   - `RNASEQ_METADATA_FILE`: path to the clinical metadata TSV (`config/samples_metadata.example.tsv` defines the expected columns).

3. Place your private inputs (all git-ignored) in:
   - `data/alignment/samples/{controls,patients}/` (`.bam` and `.bai` files).
   - `data/rnaseq/counts/` (`mRNA_genes_readcount.csv`, `mRNA_gene.FPKM.csv`).
   - `data/rnaseq/metadata/samples_metadata.tsv`.
   - `config/private/prioritized_controls.txt` (based on `config/prioritized_controls.example.txt`).
   - `config/private/cohorts_bam/variant_groups/bam_<VARIANT>.txt` (based on `config/bam_variant.example.txt`).
   - `config/private/variant_samples.json` (optional, based on `config/variant_samples.example.json`).

---

## Module Reference & Commands

| Module | Primary Inputs | Generated Outputs | Command / Execution |
|---|---|---|---|
| **STAR Alignment** | `RAW_FASTQ_DIR`, `STAR_GENOME_DIR` | `data/alignment/samples/patients/aligned_bams/*.bam(.bai)` | `./src/alignment/run_star.sh` |
| **Per-Variant rMATS** | `references/MYBPC3.gtf`, `config/private/cohorts_bam/`, `config/private/prioritized_controls.txt` | `results/splicing/rmats_by_variant/<VARIANT>/` | `./src/splicing/run_rmats_by_variant.sh [VARIANT]` |
| **Sashimi Plots** | rMATS outputs + private BAM lists | `results/splicing/sashimi_by_variant/<VARIANT>/` | `./src/splicing/run_sashimi_by_variant.sh [VARIANT] [EVENT]` |
| **Locus Filtering** | rMATS outputs + `config/variants_mybpc3.json` | `results/splicing/filtered_by_locus/` (`TSV`, `XLSX`, `locus_report.txt`) | `python3 src/splicing/filter_by_locus.py [--window-bp 1500] [--fdr 0.05]` |
| **DESeq2 (HCM vs Control)** | `data/rnaseq/counts/*.csv`, `RNASEQ_METADATA_FILE` | `results/rnaseq/tables/*.csv`, `results/rnaseq/figures/{pca,volcano,heatmap}/`, HTML | `Rscript -e "rmarkdown::render('src/rnaseq/deseq2_hcm_vs_control.Rmd', output_dir = 'results/rnaseq/reports_html')"` |
| **DESeq2 (Trunc vs Non-Trunc)** | `data/rnaseq/counts/*.csv`, `RNASEQ_METADATA_FILE` | `results/rnaseq/tables/*.csv`, `results/rnaseq/figures/{volcano,venn}/`, HTML | `Rscript -e "rmarkdown::render('src/rnaseq/deseq2_truncating_vs_nontrunc.Rmd', output_dir = 'results/rnaseq/reports_html')"` |
| **Functional Enrichment** | `results/rnaseq/tables/*.csv` (or legacy `.ods`) | `results/rnaseq/enrichment/{tables/*.csv,figures/*.pdf}` | Run `notebooks/functional_enrichment.ipynb` |
| **AlphaGenome Scoring** | `config/alphagenome_variants.json`, `references/MYBPC3.gtf` | `results/alphagenome/splicing_scores.csv` | Run `notebooks/alphagenome_predictions.ipynb` |
| **AlphaGenome Plots** | `config/alphagenome_variants.json`, `references/MYBPC3.gtf` | `results/alphagenome/figures_pdf/*.pdf` | Run `notebooks/alphagenome_plots.ipynb` |
