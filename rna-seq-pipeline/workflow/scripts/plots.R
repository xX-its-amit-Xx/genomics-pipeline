#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
res_file <- args[1]
vst_file <- args[2]
enrichment_file <- args[3]
samples_file <- args[4]
out_dir <- args[5]

dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)

# Read data
res <- read.csv(res_file, row.names=1)
vst <- read.csv(vst_file, row.names=1)
ego_df <- read.csv(enrichment_file, row.names=1)
coldata <- read.table(samples_file, header=TRUE, row.names=1, stringsAsFactors=TRUE)

# 1. PCA Plot
pca <- prcomp(t(vst))
pca_data <- as.data.frame(pca$x)
pca_data$condition <- coldata$condition
p_pca <- ggplot(pca_data, aes(PC1, PC2, color=condition)) + 
  geom_point(size=3) + theme_minimal() + ggtitle("PCA of VST Data")
ggsave(file.path(out_dir, "pca_plot.png"), plot=p_pca, width=6, height=5)

# 2. Volcano Plot
p_volcano <- EnhancedVolcano(res,
    lab = rownames(res),
    x = 'log2FoldChange',
    y = 'padj',
    title = 'Infected vs Mock',
    pCutoff = 0.05,
    FCcutoff = 1.0)
ggsave(file.path(out_dir, "volcano_plot.png"), plot=p_volcano, width=8, height=8)

# 3. Heatmap
sig_genes <- rownames(res)[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1)]
if(length(sig_genes) > 50) sig_genes <- sig_genes[1:50]
if(length(sig_genes) > 1) {
    mat <- vst[sig_genes, ]
    mat <- mat - rowMeans(mat)
    annotation_col <- data.frame(Condition = coldata$condition)
    rownames(annotation_col) <- rownames(coldata)
    png(file.path(out_dir, "heatmap.png"), width=800, height=800)
    pheatmap(mat, annotation_col=annotation_col, show_rownames=FALSE, main="Top DE Genes")
    dev.off()
}

# 4. Enrichment Plot (if any results)
if(nrow(ego_df) > 0) {
    # Convert dataframe back to enrichResult is tricky, so we'll plot manually
    ego_df$GeneRatio_num <- sapply(ego_df$GeneRatio, function(x) {
        parts <- as.numeric(unlist(strsplit(as.character(x), "/")))
        parts[1] / parts[2]
    })
    top10 <- head(ego_df[order(ego_df$p.adjust), ], 10)
    p_enrich <- ggplot(top10, aes(x=GeneRatio_num, y=reorder(Description, GeneRatio_num), size=Count, color=p.adjust)) +
        geom_point() + scale_color_continuous(low="red", high="blue") +
        theme_bw() + ylab("") + xlab("Gene Ratio") + ggtitle("Top 10 Enriched GO Terms")
    ggsave(file.path(out_dir, "enrichment_dotplot.png"), plot=p_enrich, width=8, height=6)
}
