# Step 1: Load Packages
# Load required packages
library(tidyverse)
library(MetaVolcanoR)

# Step 2: Load MetaVolcano-ready CSV Files
# Load DESeq2 results for MetaVolcano
# Load MetaVolcano-ready datasets

GSE262612_diffexp <- read.csv(
  "outputs/prepare_deseq2/GSE262612.csv"
)

GSE253274_diffexp <- read.csv(
  "outputs/prepare_deseq2/GSE253274.csv"
)

GSE239806_diffexp <- read.csv(
  "outputs/prepare_deseq2/GSE239806.csv"
)

GSE135668_diffexp <- read.csv(
  "outputs/prepare_deseq2/GSE135668.csv"
)

# Step 3 — Define Input File Paths
# Define all study file paths

files <- c(
  GSE262612 = "outputs/prepare_deseq2/GSE262612.csv",
  GSE253274 = "outputs/prepare_deseq2/GSE253274.csv",
  GSE239806 = "outputs/prepare_deseq2/GSE239806.csv",
  GSE135668 = "outputs/prepare_deseq2/GSE135668.csv"
)

# Step 4 — Create prepare_study() Function

# Prepare individual study data

prepare_study <- function(path) {
  
  read.csv(path) |>
    dplyr::filter(
      !is.na(Symbol),
      Symbol != "",
      !is.na(Log2FC),
      !is.na(pvalue),
      !is.na(CI.L),
      !is.na(CI.R)
    ) |>
    dplyr::group_by(Symbol) |>
    dplyr::slice_min(
      pvalue,
      n = 1,
      with_ties = FALSE
    ) |>
    dplyr::ungroup() |>
    as.data.frame()
}

# Step 5 — Apply Function to All Studies
# Prepare all four studies

studies <- lapply(
  files,
  prepare_study
)

# Step 6 — Verify Prepared Studies
# Check number of studies
length(studies)

# Check study names
names(studies)

# Check number of genes in each study
sapply(studies, nrow)

# Inspect first six rows
head(studies[[1]])

# Step 7 — Run Random Effects Model
# Run Random Effects Model meta-analysis

rem_results <- rem_mv(
  diffexp = studies,
  metathr = 0.01
)

# Step 8 — Extract Meta-analysis Results
# Extract meta-analysis results

rem_result <- rem_results@metaresult

# Step 9 — Save REM Results
# Create output directory
dir.create(
  "outputs/random_effects_model/results",
  recursive = TRUE,
  showWarnings = FALSE
)

# Save REM results
write.csv(
  rem_result,
  "outputs/random_effects_model/results/rem_results.csv",
  row.names = FALSE
)
