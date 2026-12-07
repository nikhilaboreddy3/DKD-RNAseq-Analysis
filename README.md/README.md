# RNA-seq Analysis of Diabetic Nephropathy and Hypertensive Nephrosclerosis

## Project Overview
This project analyzes gene expression data from human kidney biopsy samples to investigate molecular expression changes associated with Type 2 diabetic nephropathy (T2DN) and hypertensive nephrosclerosis (HN), compared with control samples.

## Dataset
- GEO Accession: GSE166239
- Organism: Homo sapiens
- Samples: 18
- Control: 6
- Type 2 Diabetic Nephropathy: 6
- Hypertensive Nephrosclerosis: 6

Dataset: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166239

## Tools and Technologies
- R and RStudio
- DESeq2
- ggplot2
- pheatmap
- clusterProfiler
- org.Hs.eg.db

## Analysis Workflow
1. Dataset loading and sample metadata preparation
2. Differential gene expression analysis using DESeq2
3. Age-adjusted statistical modelling
4. Gene annotation using Ensembl IDs
5. Gene Ontology Biological Process enrichment
6. PCA and sample distance analysis
7. Volcano plots and heatmap visualization

## Main Comparisons
- T2DN vs Control
- HN vs Control
- T2DN vs HN

## Results
The analysis identified differential gene expression patterns in both disease groups compared with controls.

GO Biological Process enrichment for T2DN vs Control highlighted immune-related processes, including:
- Adaptive immune response
- T-cell activation
- Regulation of leukocyte activation
- Leukocyte-mediated immunity

## Project Structure
- `Data/` – Input data and sample information
- `Scripts/` – R analysis script
- `Results/` – Differential expression and enrichment tables
- `Figures/` – PCA, volcano plots and heatmaps

## Limitations
- This analysis uses bulk kidney biopsy expression data and cannot identify cell-specific expression changes.
- The supplementary count matrix provenance should be considered when interpreting DESeq2 results.
- Findings represent associations and do not establish causality.
- Independent dataset validation is not included.

## Reference
Nordbø et al. (2023). *Transcriptomic analysis reveals partial epithelial–mesenchymal transition and inflammation as common pathogenic mechanisms in hypertensive nephrosclerosis and Type 2 diabetic nephropathy.*

## Author
Bioinformatics Project – R-based RNA-seq analysis.
