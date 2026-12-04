# Install CRAN and Bioconductor packages required for DESeq2 differential expression analyses

cran_packages <- c(
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "ggrepel",
  "pheatmap",
  "RColorBrewer",
  "circlize",
  "ggVennDiagram",
  "rmarkdown",
  "knitr"
)

bioc_packages <- c(
  "DESeq2",
  "EnhancedVolcano",
  "ComplexHeatmap",
  "clusterProfiler",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "ReactomePA"
)

missing_cran <- setdiff(cran_packages, rownames(installed.packages()))
if (length(missing_cran) > 0) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

missing_bioc <- setdiff(bioc_packages, rownames(installed.packages()))
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}
