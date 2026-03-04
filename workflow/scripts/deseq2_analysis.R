#!/usr/bin/env Rscript
# DESeq2 Differential Expression Analysis
# RNA-seq Pipeline

library(DESeq2)
library(optparse)
library(tximport)

# Parse arguments
option_list <- list(
    make_option(c("-c", "--counts"), type="character", help="Count matrix from featureCounts"),
    make_option(c("-s", "--samples"), type="character", help="Sample metadata file"),
    make_option(c("-o", "--output"), type="character", help="Output directory"),
    make_option(c("-d", "--design"), type="character", default="~condition", help="DESeq2 design formula"),
    make_option(c("-a", "--alpha"), type="numeric", default=0.05, help="Significance threshold"),
    make_option(c("-f", "--lfc"), type="numeric", default=1, help="Log2 fold change threshold")
)

opt <- parse_args(OptionParser(option_list=option_list))

# Load count data
count_data <- read.table(opt$counts, header=TRUE, row.names=1, check.names=FALSE)

# Remove first column (Chr, Start, End, Strand, Length) if present
if(ncol(count_data) > 0) {
    # featureCounts output has Geneid as first column
    # Keep only numeric columns (sample counts)
    count_cols <- which(sapply(count_data, is.numeric))
    count_data <- count_data[, count_cols, drop=FALSE]
}

# Load sample metadata
sample_data <- read.table(opt$samples, header=TRUE, row.names=1)

# Ensure column names match
common_samples <- intersect(colnames(count_data), rownames(sample_data))
count_data <- count_data[, common_samples, drop=FALSE]
sample_data <- sample_data[common_samples, , drop=FALSE]

# Ensure condition is a factor
sample_data$condition <- factor(sample_data$condition)

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
    countData = count_data,
    colData = sample_data,
    design = as.formula(opt$design)
)

# Filter low count genes
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

# Run DESeq2
dds <- DESeq(dds)

# Get results
res <- results(dds, alpha=opt$alpha, lfcThreshold=opt$lfc)

# Add gene symbols (using row names as Entrez IDs for now)
res$symbol <- rownames(res)
res$gene_id <- rownames(res)

# Sort by p-value
res <- res[order(res$padj), ]

# Save results
write.table(as.data.frame(res),
            file=file.path(opt$output, "results.tsv"),
            sep="\t", quote=FALSE, row.names=TRUE)

# Save significant genes
sig_genes <- subset(res, padj < opt$alpha & abs(log2FoldChange) > opt$lfc)
write.table(as.data.frame(sig_genes),
            file=file.path(opt$output, "significant_genes.tsv"),
            sep="\t", quote=FALSE, row.names=TRUE)

# VST transformation
vst_data <- vst(dds, blind=FALSE)
vst_matrix <- assay(vst_data)
write.table(vst_matrix,
            file=file.path(opt$output, "vst_transformed.txt"),
            sep="\t", quote=FALSE, row.names=TRUE)

# Save DESeq2 object
saveRDS(dds, file=file.path(opt$output, "dds.rds"))

# Print summary
cat("\n=== DESeq2 Analysis Summary ===\n")
cat("Total genes tested:", nrow(res), "\n")
cat("Significant genes (padj <", opt$alpha, "& |log2FC| >", opt$lfc, "):", nrow(sig_genes), "\n")
cat("Up-regulated:", sum(sig_genes$log2FoldChange > 0, na.rm=TRUE), "\n")
cat("Down-regulated:", sum(sig_genes$log2FoldChange < 0, na.rm=TRUE), "\n")
cat("\nResults saved to:", opt$output, "\n")
