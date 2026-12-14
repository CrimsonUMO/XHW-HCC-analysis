# XHW-HCC-analysis

Bioinformatics analysis scripts for the Xihuang Wan (XHW) anti-hepatocellular carcinoma study (transcriptomics + metabolomics).

Scripts are numbered in pipeline order:

| # | Script | Content |
|---|--------|---------|
| 1 | `1_DEG.R` | Differential expression analysis (limma / DESeq2 / edgeR) |
| 2 | `2_enrichment.R` | GO / KEGG enrichment analysis (clusterProfiler) |
| 3 | `3_ssGSEA.R` | Single-sample GSEA gene set scoring (GSVA, MSigDB Hallmark / C2) |
| 4 | `4_CIBERSORT.R` | Immune cell infiltration estimation (CIBERSORT source script v1.03) |
| 5 | `5_metabolomics.R` | Untargeted metabolomics analysis (MetaboAnalystR / ropls) |
| 6 | `6_joint_analysis.R` | Transcriptome-metabolome joint analysis |
| 7 | `7_KM_plot.R` | Kaplan-Meier survival plots |

## Environment

R with the following key packages:

`limma`, `DESeq2`, `edgeR`, `FactoMineR`, `clusterProfiler`, `org.Mm.eg.db`, `GSVA`, `msigdbr`, `MetaboAnalystR`, `ropls`, `pheatmap`, `ggplot2`, `patchwork`

`4_CIBERSORT.R` is the original CIBERSORT source script (Newman et al., v1.03); it requires `e1071`, `parallel` and `preprocessCore`.
