#!/usr/bin/env Rscript
# Enrichment Analysis using clusterProfiler
# RNA-seq Pipeline

library(clusterProfiler)
library(org.Dm.eg.db)
library(ggplot2)
library(optparse)

# Parse arguments
option_list <- list(
    make_option(c("-s", "--sig_genes"), type="character", help="Significant genes file"),
    make_option(c("-a", "--all_genes"), type="character", help="All genes file"),
    make_option(c("-o", "--output"), type="character", help="Output directory"),
    make_option(c("-p", "--pval"), type="numeric", default=0.05, help="P-value cutoff"),
    make_option(c("-q", "--qval"), type="numeric", default=0.2, help="Q-value cutoff"),
    make_option(c("--min_size"), type="numeric", default=10, help="Minimum gene set size"),
    make_option(c("--max_size"), type="numeric", default=500, help="Maximum gene set size")
)

opt <- parse_args(OptionParser(option_list=option_list))

# Load significant genes
sig_data <- read.table(opt$sig_genes, header=TRUE, row.names=1)
sig_genes <- rownames(sig_data)

# Load all genes
all_data <- read.table(opt$all_genes, header=TRUE, row.names=1)
all_genes <- rownames(all_data)

# Convert gene IDs to Entrez format (assuming gene symbols for now)
# In a real pipeline, you'd use bitr to convert
gene_list <- sig_genes

# GO Enrichment
cat("Running GO enrichment analysis...\n")
ego <- enrichGO(
    gene = gene_list,
    universe = all_genes,
    OrgDb = org.Dm.eg.db,
    keyType = "SYMBOL",
    ont = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff = opt$pval,
    qvalueCutoff = opt$qval,
    minGSSize = opt$min_size,
    maxGSSize = opt$max_size
)

# Save GO results
if (!is.null(ego)) {
    ego_df <- as.data.frame(ego)
    write.table(ego_df,
                file=file.path(opt$output, "go_enrichment.tsv"),
                sep="\t", quote=FALSE, row.names=FALSE)
    
    # Plot GO enrichment
    png(file.path(opt$output, "go_dotplot.png"), width=1200, height=800, res=150)
    print(dotplot(ego, showCategory=15, font.size=10) + ggtitle("GO Enrichment"))
    dev.off()
}

# KEGG Enrichment
cat("Running KEGG pathway enrichment...\n")

# Convert gene symbols to Entrez IDs for KEGG
gene_entrez <- bitr(gene_list, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Dm.eg.db)
all_entrez <- bitr(all_genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Dm.eg.db)

ekegg <- enrichKEGG(
    gene = gene_entrez$ENTREZID,
    universe = all_entrez$ENTREZID,
    organism = "dme",
    pAdjustMethod = "BH",
    pvalueCutoff = opt$pval,
    qvalueCutoff = opt$qval,
    minGSSize = opt$min_size,
    maxGSSize = opt$max_size
)

# Save KEGG results
if (!is.null(ekegg)) {
    ekegg_df <- as.data.frame(ekegg)
    write.table(ekegg_df,
                file=file.path(opt$output, "kegg_enrichment.tsv"),
                sep="\t", quote=FALSE, row.names=FALSE)
    
    # Plot KEGG enrichment
    png(file.path(opt$output, "kegg_dotplot.png"), width=1200, height=800, res=150)
    print(dotplot(ekegg, showCategory=15, font.size=10) + ggtitle("KEGG Pathway Enrichment"))
    dev.off()
}

# Print summary
cat("\n=== Enrichment Analysis Summary ===\n")
if (!is.null(ego)) {
    cat("GO terms enriched:", nrow(ego_df), "\n")
}
if (!is.null(ekegg)) {
    cat("KEGG pathways enriched:", nrow(ekegg_df), "\n")
}
cat("Results saved to:", opt$output, "\n")
