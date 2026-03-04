#!/usr/bin/env Rscript

# Parse arguments
args <- commandArgs(trailingOnly=TRUE)
counts_file <- args[1]
samples_file <- args[2]
out_results <- args[3]
out_vst <- args[4]

library(DESeq2)
library(dplyr)
library(tibble)

# Read counts
counts <- read.table(counts_file, header=TRUE, row.names=1, check.names=FALSE)

# Remove the extra columns from featureCounts
counts <- counts[, 6:ncol(counts)]
colnames(counts) <- gsub(".bam", "", colnames(counts))
colnames(counts) <- basename(colnames(counts))

# Read sample info
coldata <- read.table(samples_file, header=TRUE, row.names=1, stringsAsFactors=TRUE)

# Ensure sample order matches
counts <- counts[, rownames(coldata)]

# Create DESeq dataset
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = coldata,
                              design = ~ condition)

# Filter low counts
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

# Run DESeq
dds <- DESeq(dds)

# Get results
res <- results(dds)
res_ordered <- res[order(res$padj),]

# Save results
write.csv(as.data.frame(res_ordered), file=out_results)

# Variance stabilizing transformation for PCA
vsd <- vst(dds, blind=FALSE)

# Save VST counts for other tools
write.csv(assay(vsd), file=out_vst)
