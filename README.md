# Análisis Transcriptómico y de Splicing en *MYBPC3* (HCM)

Repositorio reproducible para el análisis transcriptómico, de splicing alternativo estratificado por variante y de predicción regulatoria genómica (*AlphaGenome*) en muestras de miocardiopatía hipertrófica (HCM) portadoras de variantes en **MYBPC3** frente a controles.

---

## Flujo de Trabajo

```mermaid
flowchart LR
    %% ---------- 1. Splicing ----------
    subgraph SPL["1 · Splicing por variante"]
        direction LR
        FASTQ[("FASTQ paired-end")]
        STAR["run_star.sh<br/><i>src/alignment</i>"]
        BAM[("BAM / BAI")]
        RMATS["run_rmats_by_variant.sh<br/><i>src/splicing</i>"]
        SASHIMI["run_sashimi_by_variant.sh<br/><i>src/splicing</i>"]
        FILTER["filter_by_locus.py<br/><i>src/splicing</i>"]
        SPL_OUT[/"results/splicing/<br/>tablas y Sashimi unificados"/]

        FASTQ --> STAR --> BAM
        BAM --> RMATS
        BAM --> SASHIMI
        RMATS --> SASHIMI
        RMATS --> FILTER
        SASHIMI --> FILTER
        FILTER --> SPL_OUT
    end

    %% ---------- 2. RNA-seq ----------
    subgraph RNA["2 · RNA-seq diferencial"]
        direction LR
        COUNTS[("Matrices de conteo<br/>+ metadatos")]
        DESEQ1["deseq2_hcm_vs_control.Rmd"]
        DESEQ2["deseq2_truncating_vs_nontrunc.Rmd"]
        DEGS[/"results/rnaseq/tables/*.csv<br/>+ figuras"/]
        ENRICH["functional_enrichment.ipynb<br/><i>notebooks</i>"]
        ENR_OUT[/"results/rnaseq/enrichment/"/]

        COUNTS --> DESEQ1 & DESEQ2
        DESEQ1 & DESEQ2 --> DEGS --> ENRICH --> ENR_OUT
    end

    %% ---------- 3. AlphaGenome ----------
    subgraph AG["3 · Predicción con AlphaGenome"]
        direction LR
        AG_CFG[("config/alphagenome_variants.json<br/>+ references/MYBPC3.gtf")]
        AG_PRED["alphagenome_predictions.ipynb"]
        AG_PLOT["alphagenome_plots.ipynb"]
        AG_SCORES[/"results/alphagenome/splicing_scores.csv"/]
        AG_FIGS[/"results/alphagenome/figures/ ?"/]

        AG_CFG --> AG_PRED --> AG_SCORES
        AG_CFG --> AG_PLOT --> AG_FIGS
    end

    classDef priv stroke-dasharray:5 5,stroke:#888,fill:#f4f4f4,color:#333
    classDef script fill:#e8f1ff,stroke:#4a78c2,color:#1a1a1a
    classDef out fill:#e8f7e8,stroke:#4a9a4a,color:#1a1a1a

    class FASTQ,BAM,COUNTS priv
    class STAR,RMATS,SASHIMI,FILTER,DESEQ1,DESEQ2,ENRICH,AG_PRED,AG_PLOT script
    class SPL_OUT,DEGS,ENR_OUT,AG_SCORES,AG_FIGS out
```

**Leyenda:** borde discontinuo = dato privado (no incluido en el repo) · azul = script/notebook · verde = resultado.

---

## Estructura del Repositorio

```text
.
├── .env.example                           # Plantilla de variables de entorno
├── .gitattributes                         # Normalización LF y detección de RMarkdown
├── .gitignore
├── README.md
├── requirements.txt                       # Dependencias Python (notebooks y filtrado)
├── environment_rmats.yml                  # Entorno Conda para rMATS, Sashimi, STAR y samtools
├── config/
│   ├── variants_mybpc3.json               # Metadatos públicos de variantes (GRCh38, HGVS, diseño)
│   ├── alphagenome_variants.json          # Definición y parámetros de plotting (17 variantes)
│   ├── samples_metadata.example.tsv       # Plantilla de metadatos clínicos para DESeq2
│   ├── variant_samples.example.json       # Plantilla de mapeo variante -> muestras
│   ├── controles_priorizados.example.txt  # Plantilla de BAMs de control priorizados
│   ├── bam_variant.example.txt            # Plantilla de cohorte BAM por variante
│   └── private/                           # [IGNORADO] Listas reales de cohortes y controles BAM
├── src/
│   ├── alignment/
│   │   └── run_star.sh                    # Alineamiento paired-end con STAR + indexado samtools
│   ├── splicing/
│   │   ├── run_rmats_by_variant.sh        # Ejecución de rMATS equilibrada por variante
│   │   ├── run_sashimi_by_variant.sh      # Gráficos Sashimi para eventos significativos (FDR <= 0.05)
│   │   └── filter_by_locus.py             # Filtrado al locus de cada variante (±1.5 kb) + CLI
│   └── rnaseq/
│       ├── install_packages.R             # Instalación de dependencias CRAN y Bioconductor
│       ├── deseq2_hcm_vs_control.Rmd      # Análisis diferencial DESeq2: HCM vs Control
│       └── deseq2_truncating_vs_nontrunc.Rmd # Análisis diferencial: Truncantes vs No Truncantes
├── notebooks/
│   ├── functional_enrichment.ipynb        # Enriquecimiento funcional (Enrichr / gseapy)
│   ├── alphagenome_predictions.ipynb      # Scoring de impacto en splicing con AlphaGenome
│   └── alphagenome_plots.ipynb            # Visualización de tracks y Sashimi predichos
├── references/
│   └── MYBPC3.gtf                         # Anotación génica GENCODE v38 de MYBPC3 (suficiente para AlphaGenome y rMATS)
├── data/                                  # [IGNORADO] BAM/BAI, matrices de conteo y metadatos clínicos
├── results/                               # [IGNORADO] Tablas, figuras, HTMLs y PDFs generados
├── logs/                                  # [IGNORADO] Logs de ejecución
└── archive/                               # [IGNORADO] Entregables e históricos locales
```

---

## Requisitos e Instalación

### 1. Entorno Python (notebooks y filtrado por locus)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Entorno Conda para alineamiento y splicing

```bash
conda env create -f environment_rmats.yml
conda activate rmats
```

### 3. Paquetes de R (DESeq2 y visualización)

```bash
Rscript src/rnaseq/install_packages.R
```

---

## Configuración Inicial (`.env` y datos privados)

1. Crea tu archivo `.env` a partir de la plantilla (los scripts Shell lo cargan automáticamente y los notebooks usan `python-dotenv`):

```bash
cp .env.example .env
```

2. Edita `.env` con tus rutas locales y tu clave de API:
   - `ALPHAGENOME_API_KEY`: clave para `notebooks/alphagenome_*.ipynb`.
   - `GENCODE_GTF_PATH`: por defecto apunta a `references/MYBPC3.gtf` (incluido en el repositorio y validado con AlphaGenome sin descargas adicionales); puedes sustituirlo por el GTF completo de GENCODE v38 si lo prefieres.
   - `STAR_GENOME_DIR` y `RAW_FASTQ_DIR`: índice STAR y archivos FASTQ crudos (para `run_star.sh`).
   - `RMATS_CONDA_ENV` / `SASHIMI_CONDA_ENV`: ruta al entorno Conda si no está activo en `PATH`.
   - `RNASEQ_METADATA_FILE`: ruta al archivo TSV de metadatos clínicos (`config/samples_metadata.example.tsv` muestra las columnas exactas esperadas).

3. Coloca tus datos privados (todos ignorados en Git) en:
   - `data/alignment/samples/{Controles,Enfermos}/` (`.bam` y `.bai`).
   - `data/rnaseq/counts/` (`mRNA_genes_readcount.csv`, `mRNA_gene.FPKM.csv`).
   - `data/rnaseq/metadata/samples_metadata.tsv`.
   - `config/private/controles_priorizados.txt` (basado en `config/controles_priorizados.example.txt`).
   - `config/private/cohorts_bam/grupos_variantes/bam_<VARIANTE>.txt` (basado en `config/bam_variant.example.txt`).
   - `config/private/variant_samples.json` (opcional, basado en `config/variant_samples.example.json`).

---

## Resumen de Módulos y Comandos

| Módulo | Entradas principales | Salidas generadas | Comando / Ejecución |
|---|---|---|---|
| **Alineamiento STAR** | `RAW_FASTQ_DIR`, `STAR_GENOME_DIR` | `data/alignment/samples/Enfermos/BAM_Alineados/*.bam(.bai)` | `./src/alignment/run_star.sh` |
| **rMATS por variante** | `references/MYBPC3.gtf`, `config/private/cohorts_bam/`, `config/private/controles_priorizados.txt` | `results/splicing/rMATS_Por_Variante/<VAR>/` | `./src/splicing/run_rmats_by_variant.sh [VARIANTE]` |
| **Sashimi plots** | Salidas rMATS + listas BAM privadas | `results/splicing/Sashimi_Plots_Por_Variante/<VAR>/` | `./src/splicing/run_sashimi_by_variant.sh [VARIANTE] [EVENTO]` |
| **Filtrado por locus** | Salidas rMATS + `config/variants_mybpc3.json` | `results/splicing/Filtrados_Por_Locus/` (`TSV`, `XLSX`, `informe_locus.txt`) | `python3 src/splicing/filter_by_locus.py [--window-bp 1500] [--fdr 0.05]` |
| **DESeq2 (HCM vs Ctrl)** | `data/rnaseq/counts/*.csv`, `RNASEQ_METADATA_FILE` | `results/rnaseq/tables/*.csv`, `results/rnaseq/figures/{pca,volcano,heatmap}/`, HTML | `Rscript -e "rmarkdown::render('src/rnaseq/deseq2_hcm_vs_control.Rmd', output_dir = 'results/rnaseq/reports_html')"` |
| **DESeq2 (Trunc vs NoTrunc)** | `data/rnaseq/counts/*.csv`, `RNASEQ_METADATA_FILE` | `results/rnaseq/tables/*.csv`, `results/rnaseq/figures/{volcano,venn}/`, HTML | `Rscript -e "rmarkdown::render('src/rnaseq/deseq2_truncating_vs_nontrunc.Rmd', output_dir = 'results/rnaseq/reports_html')"` |
| **Enriquecimiento funcional** | `results/rnaseq/tables/*.csv` (o `.ods` legacy) | `results/rnaseq/enrichment/{tables/*.csv,figures/*.pdf}` | Ejecutar `notebooks/functional_enrichment.ipynb` |
| **AlphaGenome scoring** | `config/alphagenome_variants.json`, `references/MYBPC3.gtf` | `results/alphagenome/splicing_scores.csv` | Ejecutar `notebooks/alphagenome_predictions.ipynb` |
| **AlphaGenome plots** | `config/alphagenome_variants.json`, `references/MYBPC3.gtf` | `results/alphagenome/figures_pdf/*.pdf` | Ejecutar `notebooks/alphagenome_plots.ipynb` |
