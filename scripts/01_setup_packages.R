# ==============================================================================
# Script 01: Environment Setup & Package Installation
# Project: Pan-Cancer Multi-Omics Analysis of TMEM45A
# ==============================================================================

chooseCRANmirror(graphics = FALSE, ind = 1)
options(timeout = 600)

cran_pkgs <- c(
  "tidyverse", "data.table", "ggplot2", "ggpubr", "patchwork", "cowplot",
  "survival", "survminer", "timeROC", "rms", "forestplot",
  "RColorBrewer", "viridis", "pheatmap", "corrplot", "ggrepel",
  "msigdbr", "tinyarray", "fmsb", "igraph", "ggraph", "scatterpie",
  "ggnewscale", "aplot", "remotes", "BiocManager"
)

new_cran <- cran_pkgs[!(cran_pkgs %in% installed.packages()[, "Package"])]
if (length(new_cran) > 0) {
  install.packages(new_cran, dependencies = TRUE)
}

bioc_pkgs <- c(
  "GEOquery", "limma", "TCGAbiolinks", "SummarizedExperiment",
  "ComplexHeatmap", "circlize", "GSVA", "GSEABase",
  "clusterProfiler", "org.Hs.eg.db", "enrichplot", "STRINGdb", "maftools"
)

new_bioc <- bioc_pkgs[!(bioc_pkgs %in% installed.packages()[, "Package"])]
if (length(new_bioc) > 0) {
  BiocManager::install(new_bioc, update = FALSE, ask = FALSE)
}

if (!requireNamespace("TCGAplot", quietly = TRUE)) {
  remotes::install_github("tjhwangxiong/TCGAplot", upgrade = "never")
}

cat("\n=========================================\n")
cat("FINAL ENVIRONMENT CHECK:\n")
cat("forestplot:", requireNamespace("forestplot", quietly = TRUE), "\n")
cat("TCGAplot  :", requireNamespace("TCGAplot", quietly = TRUE), "\n")
cat("=========================================\n")