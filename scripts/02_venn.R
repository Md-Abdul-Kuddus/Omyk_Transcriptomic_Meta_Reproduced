# Step 1 — Load Packages
library(tidyverse)
library(VennDiagram)
library(ggVennDiagram)

# Step 2 — Create Output Directories
dir.create(
  "figures/venn_diagram",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "outputs/venn",
  recursive = TRUE,
  showWarnings = FALSE
)

# Step 3 — Load Four Studies
GSE262612_diffexp <- read.csv(
  "outputs/deseq2/GSE262612.csv"
)

GSE253274_diffexp <- read.csv(
  "outputs/deseq2/GSE253274.csv"
)

GSE239806_diffexp <- read.csv(
  "outputs/deseq2/GSE239806.csv"
)

GSE135668_diffexp <- read.csv(
  "outputs/deseq2/GSE135668.csv"
)

# Step 4 — Check Column Names
colnames(GSE262612_diffexp)
colnames(GSE253274_diffexp)
colnames(GSE239806_diffexp)
colnames(GSE135668_diffexp)

# Step 5 — Check Data Dimensions
dim(GSE262612_diffexp)
dim(GSE253274_diffexp)
dim(GSE239806_diffexp)
dim(GSE135668_diffexp)

# Step 6 — Filter Significant DEGs
# Filter significant DEGs

GSE262612_diffexp <- GSE262612_diffexp |>
  dplyr::filter(
    !is.na(SYMBOL),
    !is.na(padj),
    !is.na(log2FoldChange),
    padj < 0.05,
    abs(log2FoldChange) >= 1
  )

GSE253274_diffexp <- GSE253274_diffexp |>
  dplyr::filter(
    !is.na(SYMBOL),
    !is.na(padj),
    !is.na(log2FoldChange),
    padj < 0.05,
    abs(log2FoldChange) >= 1
  )

GSE239806_diffexp <- GSE239806_diffexp |>
  dplyr::filter(
    !is.na(SYMBOL),
    !is.na(padj),
    !is.na(log2FoldChange),
    padj < 0.05,
    abs(log2FoldChange) >= 1
  )

GSE135668_diffexp <- GSE135668_diffexp |>
  dplyr::filter(
    !is.na(SYMBOL),
    !is.na(padj),
    !is.na(log2FoldChange),
    padj < 0.05,
    abs(log2FoldChange) >= 1
  )

# Step 7 — Count Significant Genes
cat("GSE262612:", nrow(GSE262612_diffexp), "\n")
cat("GSE253274:", nrow(GSE253274_diffexp), "\n")
cat("GSE239806:", nrow(GSE239806_diffexp), "\n")
cat("GSE135668:", nrow(GSE135668_diffexp), "\n")

# Step 8 — Clean Gene Symbols & Remove Duplicates
# Helper function to clean gene symbols
clean_set <- function(x) {
  x <- as.character(x)
  
  unique(
    x[!is.na(x) & trimws(x) != ""]
  )
}

# Prepare gene sets
gene_sets_all <- list(
  GSE262612 = clean_set(GSE262612_diffexp$SYMBOL),
  GSE253274 = clean_set(GSE253274_diffexp$SYMBOL),
  GSE239806 = clean_set(GSE239806_diffexp$SYMBOL),
  GSE135668 = clean_set(GSE135668_diffexp$SYMBOL)
)

# Check unique gene counts
sapply(gene_sets_all, length)

# Step 9 — Generate Four-Study Venn Diagram
# Generate four-study Venn diagram
venn_plot_all <- VennDiagram::venn.diagram(
  x = gene_sets_all,
  filename = NULL,
  fill = c(
    "#99d8c9",
    "#addd8e",
    "#bcbddc",
    "#fec44f"
  ),
  alpha = 0.6,
  cex = 0.8,
  cat.cex = 1,
  cat.col = c(
    "#2ca25f",
    "#31a354",
    "#756bb1",
    "#e6550d"
  ),
  cat.pos = c(-20, 20, -20, 20),
  cat.dist = c(0.22, 0.22, 0.1, 0.09),
  margin = 0.1,
  lwd = 2,
  disable.logging = TRUE
)

# Save Venn diagram
png(
  "figures/venn_diagram/VennDiagram.png",
  units = "in",
  width = 6,
  height = 6,
  res = 600
)

grid::grid.draw(venn_plot_all)

dev.off()

# Step 10 — Extract Common Genes Across All Four Studies
# Extract Venn region data
intersect_all <- ggVennDiagram::process_region_data(
  ggVennDiagram::Venn(gene_sets_all)
)

# Extract genes common to all four studies
intersect_genes_all <- intersect_all |>
  dplyr::filter(id == "1/2/3/4") |>
  dplyr::pull(item) |>
  as.data.frame()

# Rename column
colnames(intersect_genes_all) <- "SYMBOL"

# Save common genes
write.csv(
  intersect_genes_all,
  "outputs/venn/intersect_genes_all.csv",
  row.names = FALSE
)

# Display summary
cat(
  "Common genes across all four studies:",
  nrow(intersect_genes_all),
  "\n"
)

# Step 11 — Prepare Heat Stress Gene Sets
# Prepare Heat Stress gene sets
gene_sets_heat <- list(
  GSE262612 = clean_set(GSE262612_diffexp$SYMBOL),
  GSE135668 = clean_set(GSE135668_diffexp$SYMBOL)
)

# Check unique gene counts
sapply(gene_sets_heat, length)

# Step 12 — Generate Heat Stress Venn Diagram
# Generate Heat Stress Venn diagram
venn_plot_heat <- VennDiagram::venn.diagram(
  x = gene_sets_heat,
  filename = NULL,
  fill = c(
    "#99d8c9",
    "#fec44f"
  ),
  alpha = 0.6,
  cex = 0.8,
  cat.cex = 1,
  cat.col = c(
    "#31a354",
    "#e6550d"
  ),
  cat.pos = c(0, 0),
  cat.dist = c(0.02, 0.02),
  margin = 0.1,
  lwd = 2
)

# Save Heat Stress Venn diagram
png(
  "figures/venn_diagram/VennDiagram_Heat.png",
  units = "in",
  width = 6,
  height = 6,
  res = 600
)

grid::grid.draw(venn_plot_heat)

dev.off()

# Step 13 — Extract Common Heat Stress Genes
# Extract Venn region data
intersect_heat <- ggVennDiagram::process_region_data(
  ggVennDiagram::Venn(gene_sets_heat)
)

# Extract common genes
intersect_genes_heat <- intersect_heat |>
  dplyr::filter(id == "1/2") |>
  dplyr::pull(item) |>
  as.data.frame()

# Rename column
colnames(intersect_genes_heat) <- "SYMBOL"

# Save common Heat Stress genes
write.csv(
  intersect_genes_heat,
  "outputs/venn/intersect_genes_heat.csv",
  row.names = FALSE
)

# Display summary
cat(
  "Common Heat Stress genes:",
  nrow(intersect_genes_heat),
  "\n"
)

# Step 14 — Prepare Hypoxia Gene Sets
# Prepare Hypoxia gene sets
gene_sets_hypoxia <- list(
  GSE253274 = clean_set(GSE253274_diffexp$SYMBOL),
  GSE239806 = clean_set(GSE239806_diffexp$SYMBOL)
)

# Check unique gene counts
sapply(gene_sets_hypoxia, length)

# Step 15 — Generate Hypoxia Venn Diagram
# Generate Hypoxia Venn diagram
venn_plot_hypoxia <- VennDiagram::venn.diagram(
  x = gene_sets_hypoxia,
  filename = NULL,
  fill = c(
    "#bcbddc",
    "#addd8e"
  ),
  alpha = 0.6,
  cex = 0.8,
  cat.cex = 1,
  cat.col = c(
    "#756bb1",
    "#2ca25f"
  ),
  cat.pos = c(0, 0),
  cat.dist = c(0.02, 0.02),
  margin = 0.1,
  lwd = 2,
  scaled = FALSE
)

# Save Hypoxia Venn diagram
png(
  "figures/venn_diagram/VennDiagram_Hypoxia.png",
  units = "in",
  width = 6,
  height = 6,
  res = 600
)

grid::grid.draw(venn_plot_hypoxia)

dev.off()

# Step 16 — Extract Common Hypoxia Genes
# Extract Venn region data
intersect_hypoxia <- ggVennDiagram::process_region_data(
  ggVennDiagram::Venn(gene_sets_hypoxia)
)

# Extract common Hypoxia genes
intersect_genes_hypoxia <- intersect_hypoxia |>
  dplyr::filter(id == "1/2") |>
  dplyr::pull(item) |>
  as.data.frame()

# Rename column
colnames(intersect_genes_hypoxia) <- "SYMBOL"

# Save common Hypoxia genes
write.csv(
  intersect_genes_hypoxia,
  "outputs/venn/intersect_genes_hypoxia.csv",
  row.names = FALSE
)

# Display summary
cat(
  "Common Hypoxia genes:",
  nrow(intersect_genes_hypoxia),
  "\n"
)

# Step 17 — Final Venn Analysis Quality Check & Summary
# ---- Check Venn diagram files ----

venn_files <- c(
  "figures/venn_diagram/VennDiagram.png",
  "figures/venn_diagram/VennDiagram_Heat.png",
  "figures/venn_diagram/VennDiagram_Hypoxia.png"
)

# Check file existence
file.exists(venn_files)


# ---- Check common gene CSV files ----

common_gene_files <- c(
  "outputs/venn/intersect_genes_all.csv",
  "outputs/venn/intersect_genes_heat.csv",
  "outputs/venn/intersect_genes_hypoxia.csv"
)

# Check file existence
file.exists(common_gene_files)


# ---- Common gene summary ----

venn_summary <- data.frame(
  Analysis = c(
    "All Four Studies",
    "Heat Stress",
    "Hypoxia"
  ),
  Common_Genes = c(
    nrow(intersect_genes_all),
    nrow(intersect_genes_heat),
    nrow(intersect_genes_hypoxia)
  )
)

print(venn_summary)


# ---- Save summary ----

write.csv(
  venn_summary,
  "outputs/venn/venn_summary.csv",
  row.names = FALSE
)