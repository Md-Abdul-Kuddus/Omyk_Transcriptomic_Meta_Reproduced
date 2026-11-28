# Differential gene expression analysis

# Load packages
library(tidyverse)
library(DESeq2)
library(MetaVolcanoR)
library(ggrepel)
library(apeglm)
library(biomaRt)
library(dplyr)
library(AnnotationHub)
library(ensembldb)
library(AnnotationDbi)
library(pheatmap)
library(ggplot2)



# Load raw counts
counts_data <- readxl::read_excel("data/raw_counts/GSE239806_raw_counts.xlsx")

counts_data <- counts_data |> 
  column_to_rownames("Geneid")

rownames(counts_data)
colnames(counts_data)

# load metadata
metadata <- read.csv("data/metadata/GSE239806_metadata.csv")
glimpse(metadata)

# Prepare Sample information
col_data <- data.frame(condition = as.factor(metadata$Conditions),
                       row.names = colnames(counts_data))
dim(counts_data)
dim(metadata)
head(metadata)

# Compare sample IDs
setdiff(metadata$Samples, colnames(counts_data))

setdiff(colnames(counts_data), metadata$Samples)

# Match metadata with count matrix
metadata <- metadata[
  match(colnames(counts_data), metadata$Samples),
]

# Set sample IDs as row names
rownames(metadata) <- metadata$Samples

# Prepare sample information
col_data <- data.frame(
  condition = factor(metadata$Conditions),
  row.names = metadata$Samples
)

# Verify alignment
stopifnot(
  identical(rownames(col_data), colnames(counts_data))
)

col_data

table(col_data$condition)

nrow(col_data)
ncol(counts_data)

# Making sure the row names in `col_data` (metadata) must be matches to columns names in `counts_data`

colnames(counts_data)
rownames(col_data)
all(rownames(col_data) %in% colnames(counts_data))

# Are they in same order?
all(rownames(col_data) == colnames(counts_data))

# Prepare count matrix
# Inspect imported count table
str(counts_data)
# Convert gene counts to numeric
counts_data <- counts_data |>
  mutate_all(as.numeric)
# Verify conversion
str(counts_data)
# Convert to matrix
counts_data <- as.matrix(counts_data)
# Verify object type
class(counts_data) # class means data type (numeric, character, matrix, data.frame)
str(counts_data) # data structure


# Create DESeq2 data object
dds <- DESeqDataSetFromMatrix(
  countData = counts_data,
  colData = col_data,
  design = ~ condition
)

# Low count filtering
cat("Genes before filtering:", nrow(dds), "\n")
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat( "Genes before filtering:",  sum(!is.na(rowSums(counts(dds)))), "\n")
cat("Genes after filtering:", nrow(dds), "\n")

# Differential expression analysis
dds <- DESeq(dds)

# Variance Stabilizing Transformation
vsd <- vst(
  dds,
  blind = FALSE
)

# Sample Distance Heatmap (QC)

sampleDists <- dist(
  t(assay(vsd))
)
sampleDistMatrix <- as.matrix(
  sampleDists
)
rownames(sampleDistMatrix) <- colnames(vsd)
colnames(sampleDistMatrix) <- colnames(vsd)
png(
  "figures/QC/GSE239806_sample_distance_heatmap.png",
  width = 2500,
  height = 2500,
  res = 300
)
pheatmap(
  sampleDistMatrix,
  clustering_distance_rows = sampleDists,
  clustering_distance_cols = sampleDists,
  main = "Sample Distance Heatmap"
)
dev.off()

# PCA
pca_data <- plotPCA(
  vsd,
  intgroup = "condition",
  ntop = 500,
  returnData = TRUE
)
percent_var <- round(
  100 * attr(
    pca_data,
    "percentVar"
  )
)
# PCA Plot
custom_colors <- c(
  "control" = "#1c9099",
  "heat stress" = "#de2d26"
)
pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = condition
  )
) +
  geom_point(
    size = 3,
    alpha = 0.9
  ) +
  geom_text_repel(
    aes(label = name),
    size = 3
  ) +
  xlab(
    paste0(
      "PC1: ",
      percent_var[1],
      "% variance"
    )
  ) +
  ylab(
    paste0(
      "PC2: ",
      percent_var[2],
      "% variance"
    )
  ) +
  ggtitle("GSE239806") +
  scale_color_manual(
    values = custom_colors
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 12
    ),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),
    aspect.ratio = 1
  )
ggsave(
  "figures/pca_plot/GSE239806_PCA.png",
  plot = pca_plot,
  width = 5,
  height = 5,
  dpi = 600,
  bg = "white"
)
# Differential Expression Results 
resultsNames(dds)

# Extract original DESeq2 results
res <- results(
  dds,
  name = "condition_hypoxia_vs_control",
  alpha = 0.05
)

# Log Fold Change Shrinkage

res_shrunk <- lfcShrink(
  dds,
  coef = "condition_hypoxia_vs_control",
  res = res,
  type = "apeglm"
)

head(res_shrunk)

# MA Plot
png(
  "figures/MA/GSE239806_MAplot.png",
  width = 2500,
  height = 2500,
  res = 300
)

plotMA(
  res_shrunk,
  ylim = c(-5, 5),
  alpha = 0.05
)

dev.off()

# Step 14: Convert to dataframe

# Original DESeq2 results
res_df <- as.data.frame(res)
res_df$Gene_ID <- sub("^gene:", "", rownames(res))
rownames(res_df) <- NULL

# Shrinkage-corrected results
res_shrunk_df <- as.data.frame(res_shrunk)
res_shrunk_df$Gene_ID <- sub("^gene:", "", rownames(res_shrunk))
rownames(res_shrunk_df) <- NULL


# Step 15: Significant DEGs
sig_deg <- res_shrunk_df |>
  dplyr::filter(
    !is.na(padj),
    !is.na(log2FoldChange),
    padj < 0.05,
    abs(log2FoldChange) >= 1
  )


# Step 16: Save all genes
write.csv(
  res_df,
  "outputs/deseq2/GSE239806_all_genes.csv",
  row.names = FALSE
)

write.csv(
  res_shrunk_df,
  "outputs/deseq2/GSE239806_shrunken_genes.csv",
  row.names = FALSE
)


# Step 17: Save significant genes
write.csv(
  sig_deg,
  "outputs/deseq2/GSE239806_significant_DEGs.csv",
  row.names = FALSE
)


# Step 18: DEG Summary Statistics
total_genes <- nrow(res_df)
total_deg <- nrow(sig_deg)

up_deg <- sum(sig_deg$log2FoldChange >= 1)
down_deg <- sum(sig_deg$log2FoldChange <= -1)

# Verify counting accuracy
stopifnot(
  total_genes > 0,
  nrow(res_df) == nrow(res_shrunk_df),
  total_deg == up_deg + down_deg
)

# Calculate DEG percentage
deg_percent <- round(100 * total_deg / total_genes, 2)

# Display summary
cat("Total genes:", total_genes, "\n")
cat("Significant DEGs:", total_deg, "\n")
cat("Upregulated:", up_deg, "\n")
cat("Downregulated:", down_deg, "\n")
cat("DEG percentage:", deg_percent, "%\n")


# Step 19: Gene ID Verification

# Inspect gene ID format
head(res_df$Gene_ID, 10)

# Count total gene IDs
length(res_df$Gene_ID)

# Count unique gene IDs
length(unique(res_df$Gene_ID))

# Check missing or empty gene IDs
sum(
  is.na(res_df$Gene_ID) |
    trimws(res_df$Gene_ID) == ""
)

# Check duplicate gene IDs
sum(duplicated(res_df$Gene_ID))

# Verify gene ID consistency
identical(
  res_df$Gene_ID,
  res_shrunk_df$Gene_ID
)

# Gene Annotation Mapping & Joining

# Initialize AnnotationHub
ah <- AnnotationHub()

# Search for Rainbow trout EnsDb resources
hits <- query(
  ah,
  c("Oncorhynchus mykiss", "EnsDb")
)

# Inspect available resources
hits

# Initialize AnnotationHub
ah <- AnnotationHub()

# Select Ensembl release 113
ah_id <- "AH119392"
edb <- ah[[ah_id]]

# Verify annotation database
stopifnot(inherits(edb, "EnsDb"))

# Prepare annotation IDs
res_df$Annotation_ID <- sub(
  "\\.[0-9]+$", "", res_df$Gene_ID
)

res_shrunk_df$Annotation_ID <- sub(
  "\\.[0-9]+$", "", res_shrunk_df$Gene_ID
)

# Verify gene ID consistency
stopifnot(
  identical(
    res_df$Annotation_ID,
    res_shrunk_df$Annotation_ID
  ),
  anyDuplicated(res_df$Annotation_ID) == 0
)

# Retrieve available Ensembl gene IDs
ens_keys <- AnnotationDbi::keys(
  edb, keytype = "GENEID"
)

# Identify matching gene IDs
ids <- intersect(
  res_df$Annotation_ID,
  ens_keys
)

# Verify that matching IDs exist
stopifnot(length(ids) > 0)

# Retrieve gene annotations
annotations <- AnnotationDbi::select(
  edb,
  keys = ids,
  keytype = "GENEID",
  columns = c("GENEID", "SYMBOL", "GENENAME")
)

# Clean and standardize annotations
annotations <- annotations |>
  transmute(
    Annotation_ID = GENEID,
    SYMBOL = na_if(trimws(SYMBOL), ""),
    GENENAME = na_if(trimws(GENENAME), "")
  ) |>
  distinct()

# Check duplicate annotation IDs
stopifnot(
  anyDuplicated(annotations$Annotation_ID) == 0
)

# Annotate original DESeq2 results
anno_df <- res_df |>
  left_join(
    annotations,
    by = "Annotation_ID",
    relationship = "one-to-one"
  )

# Annotate shrinkage-corrected results
anno_shrunk_df <- res_shrunk_df |>
  left_join(
    annotations,
    by = "Annotation_ID",
    relationship = "one-to-one"
  )

# Verify gene consistency
stopifnot(
  identical(anno_df$Gene_ID, res_df$Gene_ID),
  identical(anno_shrunk_df$Gene_ID, res_shrunk_df$Gene_ID)
)

# Inspect annotated results
head(anno_df)
head(anno_shrunk_df)

# Annotation Mapping Quality Check

total_genes <- nrow(anno_df)

# Verify annotation consistency
stopifnot(
  total_genes > 0,
  total_genes == nrow(res_df),
  identical(anno_df$Gene_ID, res_df$Gene_ID)
)

# Identify missing or empty gene symbols
missing_symbol <- is.na(anno_df$SYMBOL) |
  trimws(anno_df$SYMBOL) == ""

# Count mapped and unmapped genes
unmapped_genes <- sum(missing_symbol)
mapped_genes <- total_genes - unmapped_genes

# Calculate mapping percentages
mapping_rate <- round(
  mean(!missing_symbol) * 100, 2
)

unmapped_rate <- round(
  mean(missing_symbol) * 100, 2
)

# Check duplicate gene symbols
mapped_symbols <- anno_df$SYMBOL[!missing_symbol]

duplicate_symbols <- sum(
  duplicated(mapped_symbols)
)

# Display annotation summary
cat("Total genes:", total_genes, "\n")
cat("Mapped genes:", mapped_genes, "\n")
cat("Unmapped genes:", unmapped_genes, "\n")
cat("Mapping rate:", mapping_rate, "%\n")
cat("Unmapped rate:", unmapped_rate, "%\n")
cat("Duplicate symbol entries:", duplicate_symbols, "\n")

# Step 22 — Save Annotated Results
# Save annotated original DESeq2 results
write.csv(
  anno_df,
  "outputs/deseq2/GSE239806.csv",
  row.names = FALSE
)

# Save annotated shrinkage-corrected results
write.csv(
  anno_shrunk_df,
  "outputs/deseq2/GSE239806_annotated_shrunken.csv",
  row.names = FALSE
)

# Extract annotated significant DEGs
sig_deg_annotated <- anno_shrunk_df |>
  dplyr::filter(
    !is.na(padj),
    !is.na(log2FoldChange),
    padj < 0.05,
    abs(log2FoldChange) >= 1
  )

# Verify DEG consistency
stopifnot(
  identical(
    sig_deg_annotated$Gene_ID,
    sig_deg$Gene_ID
  )
)

# Save annotated significant DEGs
write.csv(
  sig_deg_annotated,
  "outputs/deseq2/GSE239806_annotated_significant_DEGs.csv",
  row.names = FALSE
)

# Verify output files
stopifnot(
  all(file.exists(
    "outputs/deseq2/GSE239806.csv",
    "outputs/deseq2/GSE239806_annotated_shrunken.csv",
    "outputs/deseq2/GSE239806_annotated_significant_DEGs.csv"
  ))
)

cat("Annotated results saved successfully.\n")


# Prepare data for volcano plot
volcano_df <- anno_shrunk_df |>
  dplyr::filter(
    is.finite(log2FoldChange),
    !is.na(padj)
  ) |>
  dplyr::mutate(
    Regulation = dplyr::case_when(
      padj < 0.05 & log2FoldChange >= 1 ~ "Upregulated",
      padj < 0.05 & log2FoldChange <= -1 ~ "Downregulated",
      TRUE ~ "Not significant"
    ),
    
    neg_log10_padj = -log10(
      pmax(padj, .Machine$double.xmin)
    ),
    
    Label = dplyr::if_else(
      is.na(SYMBOL) | trimws(SYMBOL) == "",
      Gene_ID,
      SYMBOL
    )
  )

# Select top 10 significant genes for labeling
top_genes <- volcano_df |>
  dplyr::filter(
    Regulation != "Not significant"
  ) |>
  dplyr::arrange(
    padj,
    dplyr::desc(abs(log2FoldChange))
  ) |>
  dplyr::slice_head(n = 10)

# Inspect top 10 significant genes
top_genes

# Define custom colors
volcano_colors <- c(
  "Upregulated" = "#de2d26",
  "Downregulated" = "#1c9099",
  "Not significant" = "#BDBDBD"
)

# Create volcano plot
volcano_plot <- ggplot(
  volcano_df,
  aes(
    x = log2FoldChange,
    y = neg_log10_padj,
    color = Regulation
  )
) +
  geom_point(
    alpha = 0.7,
    size = 1.5
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    color = "black"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "black"
  ) +
  geom_text_repel(
    data = top_genes,
    aes(label = Label),
    size = 3,
    seed = 123,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  scale_color_manual(values = volcano_colors) +
  labs(
    title = "GSE239806 — Volcano Plot",
    x = expression(Log[2]~Fold~Change),
    y = expression(-Log[10]~Adjusted~P~value),
    color = "Regulation"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.position = "bottom"
  )

# Display volcano plot
print(volcano_plot)

# Create figure directory if missing
if (!dir.exists("figures/volcano_plot")) {
  dir.create(
    "figures/volcano_plot",
    recursive = TRUE
  )
}

# Export volcano plot
ggsave(
  filename = "figures/volcano_plot/GSE239806.png",
  plot = volcano_plot,
  width = 7,
  height = 6,
  units = "in",
  bg = "white",
  dpi = 600
)

# Prepare MetaVolcano-ready Data

# Prepare data for MetaVolcanoR
deg_table <- prepare_deseq2(
  anno_df,
  gene_column = "SYMBOL"
)

# Create output directory if missing
dir.create(
  "outputs/prepare_deseq2",
  recursive = TRUE,
  showWarnings = FALSE
)

# Save MetaVolcano-ready data
write.csv(
  deg_table,
  "outputs/prepare_deseq2/GSE239806.csv",
  row.names = FALSE
)

# Verify saved file
stopifnot(
  file.exists("outputs/prepare_deseq2/GSE239806.csv")
)

# Inspect prepared data
head(deg_table)

# Check column names
colnames(deg_table)

cat(
  "MetaVolcano-ready data saved successfully.\n"
)

