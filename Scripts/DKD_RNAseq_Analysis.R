install.packages("BiocManager")
BiocManager::version()
BiocManager::install("DESeq2")
library(DESeq2)
packageVersion("DESeq2")
library(DESeq2)
BiocManager::install("DESeq2", ask = FALSE, update = FALSE)
library(DESeq2)
packageVersion("DESeq2")

con <- gzfile(count_file, "rt")
readLines(con, n = 6)
close(con)
counts_data <- read.delim(
  gzfile(count_file),
  check.names = FALSE
)
dim(counts_data)
colnames(counts_data)
all(sapply(counts_data[-1], function(x) {
  all(!is.na(x) & x >= 0 & x == floor(x))
}))
anyDuplicated(counts_data$contig)
summary(counts_data$Ctrl_1)
summary(counts_data$T2DN_1)
head(counts_data, 10)
library_sizes <- colSums(counts_data[, -1])

library_sizes
barplot(
  library_sizes,
  las = 2,
  main = "Library Sizes of DKD Study Samples",
  ylab = "Total Counts",
  col = "skyblue"
)
qc_table <- data.frame(
  Sample = names(library_sizes),
  Group = sub("_.*", "", names(library_sizes)),
  Total_Counts = as.numeric(library_sizes)
)

qc_table[order(qc_table$Total_Counts), ]
zero_percent <- colMeans(counts_data[, -1] == 0) * 100

round(zero_percent, 2)
sample_cor <- cor(
  counts_data[, -1],
  method = "spearman"
)

round(sample_cor, 2)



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
  )
)

print(sample_info)



sample_info$Age <- c(
  34, 37, 22, 39, 48, 33,
  53, 42, 81, 57, 59, 65,
  59, 58, 57, 60, 50, 55
)

print(sample_info)


identical(
  colnames(counts_data)[-1],
  sample_info$Sample_ID
)


rownames(sample_info) <- sample_info$Sample_ID

sample_info$Condition <- factor(
  sample_info$Condition,
  levels = c("Control", "T2DN", "HN")
)

print(sample_info)



identical(
  colnames(counts_data)[-1],
  rownames(sample_info)
)


count_matrix <- as.matrix(counts_data[, -1])

rownames(count_matrix) <- counts_data$contig

dim(count_matrix)



is.integer(count_matrix)


library(DESeq2)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ Age + Condition
)

dds


keep <- rowSums(counts(dds)) >= 10

dds <- dds[keep, ]

dim(dds)


dds$Condition <- relevel(dds$Condition, ref = "Control")

dds <- DESeq(dds)


resultsNames(dds)


res_T2DN <- results(
  dds,
  name = "Condition_T2DN_vs_Control"
)

summary(res_T2DN)


res_T2DN_df <- as.data.frame(res_T2DN)

write.csv(
  res_T2DN_df,
  "T2DN_vs_Control_DEG_results.csv"
)


top_genes <- res_T2DN_df[
  order(res_T2DN_df$padj),
]

head(top_genes, 10)

requireNamespace("org.Hs.eg.db", quietly = TRUE)

"org.Hs.eg.db" %in% rownames(installed.packages())


BiocManager::install(
  "org.Hs.eg.db",
  ask = FALSE,
  update = FALSE
)

library(org.Hs.eg.db)


library(AnnotationDbi)

top10_ids <- rownames(head(top_genes, 10))

gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = top10_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

gene_symbols




top10_table <- as.data.frame(
  head(top_genes, 10)
)

top10_table$Ensembl_ID <- rownames(top10_table)

top10_table$Gene_Symbol <- gene_symbols[
  top10_table$Ensembl_ID
]

top10_table <- top10_table[
  , c("Gene_Symbol", "Ensembl_ID",
      "baseMean", "log2FoldChange",
      "pvalue", "padj")
]

print(top10_table)


all_results <- as.data.frame(res_T2DN)

all_results$Ensembl_ID <- rownames(all_results)

all_results$Gene_Symbol <- mapIds(
  org.Hs.eg.db,
  keys = all_results$Ensembl_ID,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

write.csv(
  all_results,
  "T2DN_vs_Control_Annotated_Results.csv",
  row.names = FALSE
)


sum(!is.na(all_results$Gene_Symbol))

sum(all_results$padj < 0.1, na.rm = TRUE)

head(all_results[, c(
  "Ensembl_ID", "Gene_Symbol",
  "log2FoldChange", "padj"
)])


sum(!is.na(all_results$Gene_Symbol))
sum(all_results$padj < 0.1, na.rm = TRUE)

head(counts_data[, 1:5])
library(ggplot2)

volcano_data <- as.data.frame(res_T2DN)

volcano_data$Significance <- ifelse(
  volcano_data$padj < 0.05 &
    abs(volcano_data$log2FoldChange) > 1,
  "Significant",
  "Not significant"
)
volcano_data$Significance <- ifelse(
  !is.na(volcano_data$padj) &
    volcano_data$padj < 0.05 &
    abs(volcano_data$log2FoldChange) > 1,
  "Significant",
  "Not significant"
)

install.packages("ggplot2")

install.packages("ggplot2", dependencies = FALSE)

library(ggplot2)

install.packages("S7", type = "binary")
library(S7)
library(ggplot2)

exists("res_T2DN")

volcano_data <- as.data.frame(res_T2DN)

volcano_data$Significance <- ifelse(
  !is.na(volcano_data$padj) &
    volcano_data$padj < 0.05 &
    abs(volcano_data$log2FoldChange) > 1,
  "Significant",
  "Not significant"
)

ggplot(volcano_data,
       aes(x = log2FoldChange,
           y = -log10(padj),
           color = Significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  labs(
    title = "T2DN vs Control",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +
  theme_minimal()

volcano_data$Significance <- ifelse(
  !is.na(volcano_data$padj) &
    volcano_data$padj < 0.05 &
    abs(volcano_data$log2FoldChange) > 1,
  "Significant",
  "Not significant"
)


ggplot(volcano_data,
       aes(x = log2FoldChange,
           y = -log10(padj),
           color = Significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  labs(
    title = "T2DN vs Control",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +
  theme_minimal()

save.image("DKD_Project_Workspace.RData")
exists("dds")
exists("res_T2DN")

library(DESeq2)

vsd <- vst(dds, blind = FALSE)

plotPCA(vsd, intgroup = "Condition")

pca_data <- plotPCA(
  vsd,
  intgroup = "Condition",
  returnData = TRUE
)

print(pca_data)

sampleDists <- dist(t(assay(vsd)))

sampleDistMatrix <- as.matrix(sampleDists)

heatmap(
  sampleDistMatrix,
  symm = TRUE,
  main = "Sample Distance Heatmap"
)


heatmap(
  sampleDistMatrix,
  symm = TRUE,
  scale = "none",
  main = "Sample Distance Heatmap"
)

install.packages("pheatmap")
library(pheatmap)
top20 <- res_T2DN[order(res_T2DN$padj), ]
top20 <- top20[!is.na(top20$padj), ]
top20_genes <- rownames(head(top20, 20))
heatmap_data <- assay(vsd)[top20_genes, ]
annotation_col <- data.frame(
  Condition = sample_info$Condition
)
rownames(annotation_col) <- rownames(sample_info)
pheatmap(
  heatmap_data,
  scale = "row",
  annotation_col = annotation_col,
  main = "Top 20 Differentially Expressed Genes"
)
png("Figures/Top20_Genes_Heatmap.png",
    width = 1200, height = 1000, res = 150)

pheatmap(
  heatmap_data,
  scale = "row",
  annotation_col = annotation_col,
  main = "Top 20 Differentially Expressed Genes"
)

dev.off()
library(clusterProfiler)
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("clusterProfiler")
library(clusterProfiler)
install.packages("rlang")
packageVersion("rlang")

dir.create("C:/Rpackages", showWarnings = FALSE)
install.packages("rlang", lib = "C:/Rpackages")

packageVersion("rlang", lib.loc = "C:/Rpackages")

.libPaths(c("C:/Rpackages", .libPaths()))
packageVersion("rlang")
.libPaths()
find.package("rlang")

.libPaths(c("C:/Rpackages", .libPaths()))
library(rlang)
packageVersion("rlang")
.libPaths()
getNamespaceInfo(asNamespace("rlang"), "path")
.libPaths(c("C:/Rpackages", .libPaths()))
library(clusterProfiler)
library(org.Hs.eg.db)
exists("all_results")
getwd()
load(file.choose())
exists("all_results")
sig_genes <- subset(all_results, !is.na(padj) & padj < 0.05)
gene_symbols <- unique(na.omit(sig_genes$Gene_Symbol))
length(gene_symbols)
gene_df <- bitr(
  gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
nrow(gene_df)
entrez_genes <- unique(gene_df$ENTREZID)
background_symbols <- unique(na.omit(all_results$Gene_Symbol))
background_df <- bitr(
  background_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
background_genes <- unique(background_df$ENTREZID)
ego <- enrichGO(
  gene = entrez_genes,
  universe = background_genes,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)
nrow(as.data.frame(ego))
head(as.data.frame(ego)[order(as.data.frame(ego)$p.adjust), c("Description", "GeneRatio", "p.adjust")], 10)
dotplot(ego, showCategory = 10, title = "GO Biological Process Enrichment - T2DN vs Control")
getwd()
setwd(choose.dir())
getwd()
write.csv(
  as.data.frame(ego),
  "Results/GO_Enrichment_Results.csv",
  row.names = FALSE
)
top20_df <- as.data.frame(top20)
top20_df$Ensembl_ID <- rownames(top20_df)
top20_df <- head(top20_df, 20)
write.csv(top20_df, "Results/Top20_Genes.csv", row.names = FALSE)
top20 <- res_T2DN[order(res_T2DN$padj), ]
top20 <- top20[!is.na(top20$padj), ]
top20_df <- as.data.frame(head(top20, 20))
top20_df$Ensembl_ID <- rownames(top20_df)
write.csv(top20_df, "Results/Top20_Genes.csv", row.names = FALSE)

res_HN <- results(dds, name = "Condition_HN_vs_Control")
library(DESeq2)

res_HN <- results(dds, name = "Condition_HN_vs_Control")
summary(res_HN)

res_HN_df <- as.data.frame(res_HN)
write.csv(res_HN_df, "Results/HN_vs_Control_DEG_results.csv")

res_HN_df$Ensembl_ID <- rownames(res_HN_df)

res_HN_df$Gene_Symbol <- mapIds(
  org.Hs.eg.db,
  keys = res_HN_df$Ensembl_ID,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

write.csv(
  res_HN_df,
  "Results/HN_vs_Control_Annotated_Results.csv",
  row.names = FALSE
)
library(ggplot2)

volcano_HN <- as.data.frame(res_HN)

volcano_HN$Significance <- ifelse(
  !is.na(volcano_HN$padj) &
    volcano_HN$padj < 0.05 &
    abs(volcano_HN$log2FoldChange) > 1,
  "Significant",
  "Not significant"
)


ggplot(volcano_HN,
       aes(x = log2FoldChange,
           y = -log10(padj),
           color = Significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  labs(
    title = "HN vs Control",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value"
  ) +
  theme_minimal()
res_T2DN_vs_HN <- results(
  dds,
  contrast = c("Condition", "T2DN", "HN")
)
summary(res_T2DN_vs_HN)

res_T2DN_vs_HN_df <- as.data.frame(res_T2DN_vs_HN)

write.csv(
  res_T2DN_vs_HN_df,
  "Results/T2DN_vs_HN_DEG_results.csv"
)
sig_T2DN_HN <- subset(
  res_T2DN_vs_HN_df,
  !is.na(padj) & padj < 0.1
)
nrow(sig_T2DN_HN)
sig_T2DN_HN$Ensembl_ID <- rownames(sig_T2DN_HN)

sig_T2DN_HN$Gene_Symbol <- mapIds(
  org.Hs.eg.db,
  keys = sig_T2DN_HN$Ensembl_ID,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
write.csv(
  sig_T2DN_HN,
  "Results/T2DN_vs_HN_Significant_Genes.csv",
  row.names = FALSE
)
save.image("DKD_Project_Workspace.RData")
file.exists("DKD_Project_Workspace.RData")

comparison_summary <- data.frame(
  Comparison = c(
    "T2DN vs Control",
    "HN vs Control",
    "T2DN vs HN"
  ),
  Significant_Genes = c(2348, 740, 17)
)

write.csv(
  comparison_summary,
  "Results/Comparison_Summary.csv",
  row.names = FALSE
)
list.files("Results")
write.csv
  all_results,
  "Results/T2DN_vs_Control_Annotated_Results.csv",
  row
list.files("Figures") 