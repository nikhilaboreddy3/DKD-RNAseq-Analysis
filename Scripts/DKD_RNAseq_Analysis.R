# ============================================================
# RNA-seq ANALYSIS OF DIABETIC NEPHROPATHY AND
# HYPERTENSIVE NEPHROSCLEROSIS
#
# Dataset: GSE166239
# Organism: Homo sapiens
# Tools: R, DESeq2, clusterProfiler
# ============================================================


# ============================================================
# 1. PROJECT SETUP
# ============================================================

# Set project directory
setwd("C:/Users/User/Desktop/DKD_RNAseq_Project")

# Set package library path
.libPaths(c("C:/Rpackages", .libPaths()))

# Load required packages
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

# Create output folders
dir.create("Results", showWarnings = FALSE)
dir.create("Figures", showWarnings = FALSE)


# ============================================================
# 2. DATA LOADING
# ============================================================

# Load supplementary expression count file
count_file <- "Data/Raw_Counts/GSE166239_Nordbo_et_al_counts.txt.gz"

counts_data <- read.delim(
  gzfile(count_file),
  check.names = FALSE
)

# Inspect dataset
dim(counts_data)
colnames(counts_data)

# Check gene identifiers
anyDuplicated(counts_data$contig)

# Check count values
stopifnot(
  all(sapply(counts_data[-1], function(x) {
    all(!is.na(x) & x >= 0 & x == floor(x))
  }))
)

# Create count matrix
count_matrix <- as.matrix(counts_data[, -1])

rownames(count_matrix) <- counts_data$contig

storage.mode(count_matrix) <- "integer"

dim(count_matrix)


# ============================================================
# 3. SAMPLE METADATA
# ============================================================

sample_info <- data.frame(
  Sample_ID = c(
    paste0("Ctrl_", 1:6),
    paste0("T2DN_", 1:6),
    paste0("HN_", 1:6)
  ),

  Condition = c(
    rep("Control", 6),
    rep("T2DN", 6),
    rep("HN", 6)
  ),

  Age = c(
    34, 37, 22, 39, 48, 33,
    53, 42, 81, 57, 59, 65,
    59, 58, 57, 60, 50, 55
  )
)

# Set sample IDs as row names
rownames(sample_info) <- sample_info$Sample_ID

# Define group order
sample_info$Condition <- factor(
  sample_info$Condition,
  levels = c("Control", "T2DN", "HN")
)

# Centre age around the mean
sample_info$Age_centered <-
  sample_info$Age - mean(sample_info$Age)

# Verify sample order
stopifnot(
  identical(
    colnames(count_matrix),
    rownames(sample_info)
  )
)

# Save sample metadata
write.csv(
  sample_info[, c("Sample_ID", "Condition", "Age")],
  "Data/Sample_Information/Sample_Metadata.csv",
  row.names = FALSE
)


# ============================================================
# 4. INITIAL QUALITY CONTROL
# ============================================================

# Calculate library sizes
library_sizes <- colSums(count_matrix)

# Calculate percentage of zero counts
zero_percent <- colMeans(count_matrix == 0) * 100

# Create QC summary table
qc_table <- data.frame(
  Sample = names(library_sizes),
  Group = sub("_.*", "", names(library_sizes)),
  Total_Counts = as.numeric(library_sizes),
  Zero_Percent = round(zero_percent, 2)
)

print(qc_table)

# Save QC summary
write.csv(
  qc_table,
  "Results/Initial_QC_Summary.csv",
  row.names = FALSE
)

# Calculate sample correlation
sample_cor <- cor(
  count_matrix,
  method = "spearman"
)

write.csv(
  sample_cor,
  "Results/Sample_Correlation.csv"
)

# Plot library sizes
png(
  "Figures/Library_Sizes.png",
  width = 1200,
  height = 800,
  res = 150
)

barplot(
  library_sizes,
  las = 2,
  main = "Library Sizes of Kidney Biopsy Samples",
  ylab = "Total Counts"
)

dev.off()



# ============================================================
# 5. DIFFERENTIAL GENE EXPRESSION ANALYSIS
# ============================================================

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ Age_centered + Condition
)

# Filter low-count genes
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

# Run DESeq2
dds <- DESeq(dds)

# Check model coefficients
resultsNames(dds)


# ============================================================
# 6. T2DN VS CONTROL
# ============================================================

res_T2DN <- results(
  dds,
  contrast = c("Condition", "T2DN", "Control")
)

res_T2DN_df <- as.data.frame(res_T2DN)

res_T2DN_df$Ensembl_ID <- rownames(res_T2DN_df)

# Remove Ensembl version numbers for annotation
gene_ids <- sub(
  "\\..*$",
  "",
  res_T2DN_df$Ensembl_ID
)

# Convert Ensembl IDs to gene symbols
res_T2DN_df$Gene_Symbol <- mapIds(
  org.Hs.eg.db,
  keys = gene_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Save T2DN results
write.csv(
  res_T2DN_df,
  "Results/T2DN_vs_Control_Annotated_Results.csv",
  row.names = FALSE
)

write.csv(
  as.data.frame(res_T2DN),
  "Results/T2DN_vs_Control_DEG_results.csv"
)


# ============================================================
# 7. HN VS CONTROL
# ============================================================

res_HN <- results(
  dds,
  contrast = c("Condition", "HN", "Control")
)

res_HN_df <- as.data.frame(res_HN)

res_HN_df$Ensembl_ID <- rownames(res_HN_df)

gene_ids_HN <- sub(
  "\\..*$",
  "",
  res_HN_df$Ensembl_ID
)

res_HN_df$Gene_Symbol <- mapIds(
  org.Hs.eg.db,
  keys = gene_ids_HN,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Save HN results
write.csv(
  res_HN_df,
  "Results/HN_vs_Control_Annotated_Results.csv",
  row.names = FALSE
)

write.csv(
  as.data.frame(res_HN),
  "Results/HN_vs_Control_DEG_results.csv"
)


# ============================================================
# 8. T2DN VS HN
# ============================================================

res_T2DN_vs_HN <- results(
  dds,
  contrast = c("Condition", "T2DN", "HN")
)

res_T2DN_vs_HN_df <- as.data.frame(res_T2DN_vs_HN)

res_T2DN_vs_HN_df$Ensembl_ID <-
  rownames(res_T2DN_vs_HN_df)

gene_ids_comparison <- sub(
  "\\..*$",
  "",
  res_T2DN_vs_HN_df$Ensembl_ID
)

res_T2DN_vs_HN_df$Gene_Symbol <- mapIds(
  org.Hs.eg.db,
  keys = gene_ids_comparison,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Save comparison results
write.csv(
  res_T2DN_vs_HN_df,
  "Results/T2DN_vs_HN_DEG_results.csv",
  row.names = FALSE
)

# Identify significant genes
significant_T2DN_vs_HN <- subset(
  res_T2DN_vs_HN_df,
  !is.na(padj) & padj < 0.1
)

write.csv(
  significant_T2DN_vs_HN,
  "Results/T2DN_vs_HN_Significant_Genes.csv",
  row.names = FALSE
)


# ============================================================
# 9. COMPARISON SUMMARY
# ============================================================

comparison_summary <- data.frame(
  Comparison = c(
    "T2DN vs Control",
    "HN vs Control",
    "T2DN vs HN"
  ),

  Significant_Genes = c(
    sum(res_T2DN$padj < 0.1, na.rm = TRUE),
    sum(res_HN$padj < 0.1, na.rm = TRUE),
    sum(res_T2DN_vs_HN$padj < 0.1, na.rm = TRUE)
  )
)

print(comparison_summary)

write.csv(
  comparison_summary,
  "Results/Comparison_Summary.csv",
  row.names = FALSE
)


# ============================================================
# 10. STRICT DIFFERENTIAL EXPRESSION CRITERIA
# ============================================================

strict_summary <- data.frame(
  Comparison = c(
    "T2DN vs Control",
    "HN vs Control",
    "T2DN vs HN"
  ),

  Significant_Genes = c(
    sum(
      res_T2DN$padj < 0.05 &
      abs(res_T2DN$log2FoldChange) > 1,
      na.rm = TRUE
    ),

    sum(
      res_HN$padj < 0.05 &
      abs(res_HN$log2FoldChange) > 1,
      na.rm = TRUE
    ),

    sum(
      res_T2DN_vs_HN$padj < 0.05 &
      abs(res_T2DN_vs_HN$log2FoldChange) > 1,
      na.rm = TRUE
    )
  )
)

print(strict_summary)

write.csv(
  strict_summary,
  "Results/Strict_Criteria_Summary.csv",
  row.names = FALSE
)


# ============================================================
# 11. TOP 20 DIFFERENTIALLY EXPRESSED GENES
# ============================================================

top20_genes <- res_T2DN_df[
  order(res_T2DN_df$padj, na.last = NA),
]

top20_genes <- head(top20_genes, 20)

write.csv(
  top20_genes,
  "Results/Top20_Genes.csv",
  row.names = FALSE
)



# ============================================================
# 12. VOLCANO PLOTS
# ============================================================

create_volcano <- function(result_data, plot_title, file_name) {

  plot_data <- result_data[
    !is.na(result_data$padj) &
    !is.na(result_data$log2FoldChange),
  ]

  plot_data$Significance <- ifelse(
    plot_data$padj < 0.05 &
      plot_data$log2FoldChange > 1,
    "Upregulated",
    ifelse(
      plot_data$padj < 0.05 &
        plot_data$log2FoldChange < -1,
      "Downregulated",
      "Not Significant"
    )
  )

  p <- ggplot(
    plot_data,
    aes(
      x = log2FoldChange,
      y = -log10(pmax(padj, .Machine$double.xmin)),
      color = Significance
    )
  ) +
    geom_point(alpha = 0.65, size = 1.5) +
    scale_color_manual(
      values = c(
        "Upregulated" = "red",
        "Downregulated" = "blue",
        "Not Significant" = "grey"
      )
    ) +
    geom_vline(
      xintercept = c(-1, 1),
      linetype = "dashed"
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed"
    ) +
    labs(
      title = plot_title,
      x = "Log2 Fold Change",
      y = "-Log10 Adjusted P-value",
      color = "Expression"
    ) +
    theme_minimal()

  ggsave(
    file_name,
    plot = p,
    width = 8,
    height = 6,
    dpi = 300
  )

  print(p)
}

# T2DN vs Control
create_volcano(
  res_T2DN_df,
  "T2DN vs Control",
  "Figures/Volcano_T2DN_vs_Control.png"
)

# HN vs Control
create_volcano(
  res_HN_df,
  "HN vs Control",
  "Figures/Volcano_HN_vs_Control.png"
)


# ============================================================
# 13. PCA ANALYSIS
# ============================================================

vsd <- vst(
  dds,
  blind = FALSE
)

pca_data <- plotPCA(
  vsd,
  intgroup = "Condition",
  returnData = TRUE
)

percentVar <- round(
  100 * attr(pca_data, "percentVar")
)

pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = Condition
  )
) +
  geom_point(size = 4) +
  labs(
    title = "PCA of Kidney Biopsy Samples",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance")
  ) +
  theme_minimal()

ggsave(
  "Figures/PCA_T2DN_Project.png",
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)

print(pca_plot)


# ============================================================
# 14. SAMPLE DISTANCE HEATMAP
# ============================================================

sample_dist <- dist(
  t(assay(vsd))
)

sample_dist_matrix <- as.matrix(sample_dist)

rownames(sample_dist_matrix) <- colnames(vsd)
colnames(sample_dist_matrix) <- colnames(vsd)

annotation_col <- data.frame(
  Condition = sample_info$Condition
)

rownames(annotation_col) <- rownames(sample_info)

png(
  "Figures/Sample_Distance_Heatmap.png",
  width = 1200,
  height = 1000,
  res = 150
)

pheatmap(
  sample_dist_matrix,
  annotation_col = annotation_col,
  annotation_row = annotation_col,
  main = "Sample Distance Heatmap"
)

dev.off()


# ============================================================
# 15. TOP 20 GENES HEATMAP
# ============================================================

top_gene_ids <- top20_genes$Ensembl_ID

top_gene_ids <- intersect(
  top_gene_ids,
  rownames(vsd)
)

top_gene_matrix <- assay(vsd)[
  top_gene_ids,
  ,
  drop = FALSE
]

# Convert expression values to row-wise Z-scores
top_gene_scaled <- t(
  scale(t(top_gene_matrix))
)

png(
  "Figures/Top20_Genes_Heatmap.png",
  width = 1200,
  height = 1000,
  res = 150
)

pheatmap(
  top_gene_scaled,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  main = "Top 20 Differentially Expressed Genes"
)

dev.off()


# ============================================================
# 16. GENE ONTOLOGY ENRICHMENT ANALYSIS
# ============================================================

# Select significantly differentially expressed genes
significant_genes <- res_T2DN_df[
  !is.na(res_T2DN_df$padj) &
    res_T2DN_df$padj < 0.05 &
    !is.na(res_T2DN_df$Gene_Symbol) &
    res_T2DN_df$Gene_Symbol != "",
]

# Convert gene symbols to Entrez IDs
gene_conversion <- bitr(
  unique(significant_genes$Gene_Symbol),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Create background gene list
background_symbols <- unique(
  res_T2DN_df$Gene_Symbol[
    !is.na(res_T2DN_df$Gene_Symbol) &
      res_T2DN_df$Gene_Symbol != ""
  ]
)

background_conversion <- bitr(
  background_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Run GO Biological Process enrichment
ego <- enrichGO(
  gene = unique(gene_conversion$ENTREZID),
  universe = unique(background_conversion$ENTREZID),
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

# Convert GO results to a data frame
go_results <- as.data.frame(ego)

print(head(go_results))

# Save GO enrichment results
write.csv(
  go_results,
  "Results/GO_Enrichment_Results.csv",
  row.names = FALSE
)

# Generate GO dotplot when significant terms are available
if (nrow(go_results) > 0) {

  go_plot <- dotplot(
    ego,
    showCategory = 20,
    title = "GO Biological Process Enrichment"
  )

  ggsave(
    "Figures/GO_Enrichment_Dotplot.png",
    plot = go_plot,
    width = 10,
    height = 8,
    dpi = 300
  )

  print(go_plot)

} else {
  message("No significant GO terms were identified.")
}


# ============================================================
# 17. SAVE ANALYSIS OBJECTS
# ============================================================

save(
  dds,
  vsd,
  sample_info,
  res_T2DN,
  res_HN,
  res_T2DN_vs_HN,
  ego,
  file = "DKD_Analysis_Objects.RData"
)


# ============================================================
# 18. FINAL OUTPUT CHECK
# ============================================================

cat("\nRNA-seq analysis completed.\n")

cat("\nResults files:\n")
print(list.files("Results"))

cat("\nFigure files:\n")
print(list.files("Figures"))

cat("\nProject analysis finished successfully.\n")


# ============================================================
# END OF ANALYSIS SCRIPT
# ============================================================
