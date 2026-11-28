# Vote-counting Approach
# Step 1 — Load Required Packages
library(tidyverse)
library(MetaVolcanoR)

# Step 2 — Define Input File Paths
files <- c(
  GSE262612 = "outputs/prepare_deseq2/GSE262612.csv",
  GSE253274 = "outputs/prepare_deseq2/GSE253274.csv",
  GSE239806 = "outputs/prepare_deseq2/GSE239806.csv",
  GSE135668 = "outputs/prepare_deseq2/GSE135668.csv"
)

# Step 3 — Prepare Each Study for Vote-counting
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

# Step 4 — Prepare All Four Studies
# Prepare all four studies

studies <- lapply(
  files,
  prepare_study
)

# Step 5 — Run Vote-counting Meta-analysis
# Create output directories

dir.create(
  "outputs/vote_counting/results",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "outputs/vote_counting/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "outputs/vote_counting/summary",
  recursive = TRUE,
  showWarnings = FALSE
)

# Run Vote-counting Meta-analysis

mv_vote <- votecount_mv(
  diffexp = studies,
  pcriteria = "pvalue",
  foldchangecol = "Log2FC",
  genenamecol = "Symbol",
  geneidcol = NULL,
  pvalue = 0.05,
  foldchange = 0,
  metathr = 0.01,
  collaps = FALSE,
  jobname = "Vote_Counting",
  outputfolder = "outputs/vote_counting/figures",
  draw = "HTML"
)

# Step 6 — Extract Vote-counting Results
# Extract vote-counting results

vote_result <- mv_vote@metaresult

# Extract feature frequency plot
vote_frequency <- mv_vote@featurefreq

# Step 7 — Inspect Both Outputs
# Inspect result table
dim(vote_result)
head(vote_result)

# Inspect frequency plot
print(vote_frequency)

# Inspect MetaVolcano plot
print(mv_vote@MetaVolcano)

# Step 8 — Save Vote-counting Results

write.csv(
  vote_result,
  "outputs/vote_counting/results/vote_counting_results.csv",
  row.names = FALSE
)

# Step 9 — Save Vote-counting MetaVolcano Plot
# Save MetaVolcano plot

ggsave(
  filename = "outputs/vote_counting/figures/Vote_Counting_MetaVolcano.png",
  plot = mv_vote@MetaVolcano,
  width = 8,
  height = 7,
  dpi = 600
)

# Step 10 — Save Feature Frequency Plot

ggsave(
  filename = "outputs/vote_counting/figures/Feature_Frequency.png",
  plot = vote_frequency,
  width = 8,
  height = 7,
  dpi = 600
)

# Step 11 — Verify Saved Outputs
# Verify output files

list.files(
  "outputs/vote_counting",
  recursive = TRUE
)

# Step 12 — Verify Results
# Check result dimensions
dim(vote_result)

# Check column names
colnames(vote_result)

# Check first six rows
head(vote_result)

# Step 13 — Verify Both Main Plots
# Display Vote-counting MetaVolcano
print(mv_vote@MetaVolcano)

# Display Inverse Cumulative Distribution
browseURL(
  "outputs/vote_counting/figures/feature_InvCumDist_Vote_Counting.html"
)

# Step 14 — Save Complete Analysis Object
saveRDS(
  mv_vote,
  "outputs/vote_counting/results/vote_counting_object.rds"
)

file.exists(
  "outputs/vote_counting/results/vote_counting_object.rds"
)
