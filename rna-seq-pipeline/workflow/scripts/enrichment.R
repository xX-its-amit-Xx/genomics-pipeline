#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
res_file <- args[1]
out_enrichment <- args[2]

library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)

# Read DESeq2 results
res <- read.csv(res_file, row.names=1)

# Filter for significant genes
sig_genes <- rownames(res)[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1)]

# Enrichment analysis
ego <- enrichGO(gene         = sig_genes,
                OrgDb         = org.Hs.eg.db,
                keyType       = 'ENSEMBL',
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.01,
                qvalueCutoff  = 0.05)

# Save results
write.csv(as.data.frame(ego), file=out_enrichment)
