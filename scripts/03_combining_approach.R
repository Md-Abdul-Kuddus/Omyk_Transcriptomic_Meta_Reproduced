# Step 1 — Load Required Packages
library(tidyverse)
library(MetaVolcanoR)

# Step 2 — Verify Input Studies
# Check number of studies
length(studies)

# Check study names
names(studies)

# Check columns
colnames(studies[[1]])

# Check genes in each study
sapply(studies, nrow)

# Step 3 — Create Output Directories
# Create output directories

dir.create(
  "outputs/combining_approach/results",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "outputs/combining_approach/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "outputs/combining_approach/summary",
  recursive = TRUE,
  showWarnings = FALSE
)

# Step 4 — Run Combining Meta-analysis
# Run Combining Approach using Fisher's method

mv_fisher <- combining_mv(
  diffexp       = studies,
  pcriteria     = "pvalue",
  foldchangecol = "Log2FC",
  genenamecol   = "Symbol",
  metafc        = "Mean",
  metathr       = 0.01,
  collaps       = TRUE,
  jobname       = "Combining_Approach",
  outputfolder  = "outputs/combining_approach/figures",
  draw          = "HTML",
  render        = TRUE
)

# Step 5 — Extract Combining Results

fisher_result <- mv_fisher@metaresult

# Inspect results

head(fisher_result)

# Step 6 — Save Combining Results

write.csv(
  fisher_result,
  "outputs/combining_approach/results/combining_results.csv",
  row.names = FALSE
)

# Verify saved file

file.exists(
  "outputs/combining_approach/results/combining_results.csv"
)

# Step 7 — Inspect Available Results
# Check available slots
slotNames(mv_fisher)

# Check result dimensions
dim(fisher_result)

# Check result columns
colnames(fisher_result)

# Inspect first six rows
head(fisher_result)

# Step 8 — Display MetaVolcano Plot
print(mv_fisher@MetaVolcano)

# Step 9 — Verify Generated Files
# List all combining approach outputs

list.files(
  "outputs/combining_approach",
  recursive = TRUE
)

# Step 10 — Save Complete Analysis Object
# Save complete Combining Approach object

saveRDS(
  mv_fisher,
  "outputs/combining_approach/results/combining_analysis_object.rds"
)

# Step 11 — Verify Saved Object
# Verify RDS file

file.exists(
  "outputs/combining_approach/results/combining_analysis_object.rds"
)

# Reload saved object

mv_fisher_check <- readRDS(
  "outputs/combining_approach/results/combining_analysis_object.rds"
)

# Check object class

class(mv_fisher_check)

# Step 12 — Final Output Verification
# List all generated files

list.files(
  "outputs/combining_approach",
  recursive = TRUE
)
# Check result dimensions

dim(fisher_result)

# Check available columns

colnames(fisher_result)

# Check missing values

sum(is.na(fisher_result))

# Step 13 — Generate Summary Statistics
# Calculate summary statistics

combining_summary <- data.frame(
  Total_Genes = nrow(fisher_result),
  Significant_Genes = sum(
    !is.na(fisher_result$metap.adjust) &
      fisher_result$metap.adjust < 0.05
  )
)

# Save summary

write.csv(
  combining_summary,
  "outputs/combining_approach/summary/combining_summary.csv",
  row.names = FALSE
)

# Inspect summary

print(combining_summary)

# Step 14 — Verify Summary File
list.files(
  "outputs/combining_approach/summary"
)

# Save as png
ggsave(
  filename = "outputs/combining_approach/figures/Combining_MetaVolcano.png",
  plot = mv_fisher@MetaVolcano,
  width = 8,
  height = 7,
  dpi = 600
)

# Verify

file.exists(
  "outputs/combining_approach/figures/Combining_MetaVolcano.png"
)

