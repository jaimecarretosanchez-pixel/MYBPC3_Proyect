# Análisis Transcriptómico y de Splicing en *MYBPC3* (HCM)

Repositorio para el análisis transcriptómico, de splicing alternativo estratificado por variante y de predicción regulatoria genómica (*AlphaGenome*) en muestras de miocardiopatía hipertrófica (HCM) portadoras de variantes en **MYBPC3** frente a controles.

---

## Estructura del Repositorio

```text
.
├── .env.example                       # Plantilla de variables de entorno
├── .gitignore
├── README.md
├── requirements.txt                   # Dependencias Python (notebooks y filtrado)
├── environment_rmats.yml              # Entorno Conda para rMATS, Sashimi, STAR y samtools
├── config/
│   ├── variants_mybpc3.json           # Metadatos de variantes en MYBPC3 (coordenadas GRCh38, HGVS)
│   ├── variant_samples.example.json   # Plantilla de asignación privada variante -> muestras
│   ├── controles_priorizados.example.txt
│   └── private/                       # [IGNORADO] Listas reales de cohortes y controles BAM
├── src/
│   ├── alignment/
│   │   └── run_star.sh                # Alineamiento paired-end con STAR + indexado samtools
│   ├── splicing/
│   │   ├── run_rmats_by_variant.sh    # Ejecución de rMATS estratificada y equilibrada por variante
│   │   ├── run_sashimi_by_variant.sh  # Generación de gráficos Sashimi significativos (FDR <= 0.05)
│   │   └── filter_by_locus.py         # Filtrado de eventos al locus de cada variante (±1.5 kb)
│   └── rnaseq/
│       ├── install_packages.R         # Instalación de dependencias CRAN y Bioconductor
│       ├── deseq2_hcm_vs_control.Rmd  # Análisis diferencial DESeq2: HCM vs Control
│       └── deseq2_truncating_vs_nontrunc.Rmd # Análisis diferencial: Truncantes vs No Truncantes
├── notebooks/
│   ├── functional_enrichment.ipynb    # Enriquecimiento funcional (Enrichr / gseapy)
│   ├── alphagenome_predictions.ipynb  # Scoring de impacto en splicing con AlphaGenome
│   └── alphagenome_plots.ipynb        # Visualización de tracks y Sashimi predichos
├── references/
│   └── MYBPC3.gtf                     # Anotación génica de referencia de MYBPC3
├── docs/
│   └── figures/alphagenome/           # Figuras PNG de predicciones por variante
├── data/                              # [IGNORADO] BAM/BAI, matrices de conteo y metadatos clínicos
├── results/                           # [IGNORADO] Salidas de rMATS, Sashimi, DESeq2, HTML y PDFs
├── logs/                              # [IGNORADO] Logs de ejecución
└── archive/                           # [IGNORADO] Entregables e históricos locales
```

---

## Requisitos e Instalación

### 1. Entorno Python (notebooks y scripts auxiliares)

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

1. Crea tu archivo `.env` a partir de la plantilla:

```bash
cp .env.example .env
```

2. Edita `.env` con tus rutas locales y tu clave de API:
   - `ALPHAGENOME_API_KEY`: clave para los notebooks de `notebooks/alphagenome_*.ipynb`.
   - `GENCODE_GTF_PATH`: ruta al GTF de GENCODE v38 (`gencode.v38.annotation.gtf.gz`).
   - `STAR_GENOME_DIR` y `RAW_FASTQ_DIR`: índice STAR y archivos FASTQ crudos (para `run_star.sh`).
   - `RMATS_CONDA_ENV` / `SASHIMI_CONDA_ENV`: ruta al entorno Conda si no está activo en `PATH`.
   - `RNASEQ_METADATA_FILE`: ruta al archivo TSV/CSV de metadatos clínicos en `data/rnaseq/metadata/`.

3. Coloca tus datos privados (todos ignorados en Git) en:
   - `data/alignment/samples/{Controles,Enfermos}/` (`.bam` y `.bai`).
   - `data/rnaseq/counts/` (`mRNA_genes_readcount.csv`, `mRNA_gene.FPKM.csv`).
   - `data/rnaseq/metadata/samples_metadata.csv`.
   - `config/private/controles_priorizados.txt` (basado en `config/controles_priorizados.example.txt`).
   - `config/private/cohorts_bam/grupos_variantes/bam_<VARIANTE>.txt`.
   - `config/private/variant_samples.json` (opcional, basado en `config/variant_samples.example.json`).

---

## Ejecución por Módulos

### 1. Alineamiento (STAR)

```bash
export STAR_GENOME_DIR=/ruta/al/indice_star
export RAW_FASTQ_DIR=/ruta/a/fastq
./src/alignment/run_star.sh
```

### 2. Splicing alternativo en *MYBPC3* (rMATS + Sashimi + Filtrado por locus)

```bash
# Todas las variantes o una variante concreta:
./src/splicing/run_rmats_by_variant.sh
./src/splicing/run_rmats_by_variant.sh E258K

# Gráficos Sashimi (FDR <= 0.05 por defecto):
./src/splicing/run_sashimi_by_variant.sh
./src/splicing/run_sashimi_by_variant.sh E258K SE

# Filtrado al locus de cada variante (±1.5 kb) y tablas resumen:
python3 src/splicing/filter_by_locus.py
```

### 3. Expresión diferencial y enriquecimiento funcional (DESeq2 + Enrichr)

Renderiza los informes desde R o RStudio (las rutas se resuelven respecto a `PROJECT_ROOT`):

```bash
Rscript -e "rmarkdown::render('src/rnaseq/deseq2_hcm_vs_control.Rmd', output_dir = 'results/rnaseq/reports_html')"
Rscript -e "rmarkdown::render('src/rnaseq/deseq2_truncating_vs_nontrunc.Rmd', output_dir = 'results/rnaseq/reports_html')"
```

Después, ejecuta `notebooks/functional_enrichment.ipynb` para el análisis de enriquecimiento sobre las tablas generadas en `results/rnaseq/Version_2.0/CSV_Resultados/`.

### 4. Predicción regulatoria con AlphaGenome

Configura `ALPHAGENOME_API_KEY` y `GENCODE_GTF_PATH` en `.env` y ejecuta:
- `notebooks/alphagenome_predictions.ipynb`
- `notebooks/alphagenome_plots.ipynb`
