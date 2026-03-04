#!/usr/bin/env Rscript
# Visualization Scripts - PCA, Volcano, Heatmap
# RNA-seq Pipeline

library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(optparse)
library(ggrepel)

# Parse arguments
option_list <- list(
    make_option(c("-v", "--vst"), type="character", help="VST transformed data"),
    make_option(c("-r", "--results"), type="character", help="DESeq2 results"),
    make_option(c("-s", "--samples"), type="character", help="Sample metadata"),
    make_option(c("-o", "--output"), type="character", help="Output directory")
)

opt <- parse_args(OptionParser(option_list=option_list))

# Load data
vst_data <- read.table(opt$vst, header=TRUE, row.names=1)
results <- read.table(opt$results, header=TRUE, row.names=1)
samples <- read.table(opt$samples, header=TRUE, row.names=1)

# Ensure output directory exists
dir.create(opt$output, recursive=TRUE, showWarnings=FALSE)

# === PCA Plot ===
cat("Generating PCA plot...\n")

# Calculate PCA
pca_data <- prcomp(t(vst_data), scale.=TRUE)
pca_df <- data.frame(
    PC1 = pca_data$x[,1],
    PC2 = pca_data$x[,2],
    sample = colnames(vst_data),
    condition = samples[colnames(vst_data), "condition"]
)

# Calculate variance explained
var_explained <- pca_data$sdev^2 / sum(pca_data$sdev^2)

# Plot PCA
p <- ggplot(pca_df, aes(x=PC1, y=PC2, color=condition, label=sample)) +
    geom_point(size=4) +
    geom_text_repel(size=3, box.padding=0.5) +
    xlab(paste0("PC1 (", round(var_explained[1]*100, 1), "% variance)")) +
    ylab(paste0("PC2 (", round(var_explained[2]*100, 1), "% variance)")) +
    ggtitle("PCA of Samples (VST transformed)") +
    theme_bw() +
    theme(legend.position="top")

ggsave(file.path(opt$output, "pca.png"), p, width=8, height=6, dpi=300)

# === Volcano Plot ===
cat("Generating volcano plot...\n")

# Prepare data for volcano
volcano_data <- data.frame(
    gene = rownames(results),
    log2FC = results$log2FoldChange,
    pvalue = results$pvalue,
    padj = results$padj
)
volcano_data <- volcano_data[complete.cases(volcano_data), ]

# Enhanced volcano plot
p_volcano <- EnhancedVolcano(volcano_data,
    lab = volcano_data$gene,
    x = 'log2FC',
    y = 'pvalue',
    title = 'Volcano Plot: Treated vs Control',
    subtitle = 'Differential Expression Analysis',
    pCutoff = 0.05,
    FCcutoff = 1,
    pointSize = 2,
    labSize = 3,
    col = c('grey', 'grey', 'red', 'red'),
    colAlpha = 0.6,
    legendPosition = 'top')

ggsave(file.path(opt$output, "volcano.png"), p_volcano, width=10, height=8, dpi=300)

# === Heatmap of Top DE Genes ===
cat("Generating heatmap...\n")

# Get top differentially expressed genes
top_genes <- head(rownames(results[order(results$padj), ]), 30)

# Get expression data for top genes
heatmap_data <- vst_data[top_genes, ]

# Prepare annotation
annotation_col <- data.frame(
    condition = samples$condition,
    row.names = rownames(samples)
)

# Plot heatmap
p_heat <- pheatmap(heatmap_data,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    scale = "row",
    show_rownames = TRUE,
    show_colnames = TRUE,
    annotation_col = annotation_col,
    main = "Top 30 Differentially Expressed Genes",
    fontsize_row = 8,
    fontsize_col = 10)

ggsave(file.path(opt$output, "heatmap.png"), p_heat$gtable, width=10, height=10, dpi=300)

cat("\n=== Visualization Complete ===\n")
cat("Plots saved to:", opt$output, "\n")
