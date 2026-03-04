#!/usr/bin/env Rscript
# Enrichment Visualization - Dotplot and Barplot
# RNA-seq Pipeline

library(ggplot2)
library(clusterProfiler)
library(optparse)

# Parse arguments
option_list <- list(
    make_option(c("-g", "--go"), type="character", help="GO enrichment results"),
    make_option(c("-k", "--kegg"), type="character", help="KEGG enrichment results"),
    make_option(c("-o", "--output"), type="character", help="Output directory")
)

opt <- parse_args(OptionParser(option_list=option_list))

# Load GO results
go_data <- read.table(opt$go, header=TRUE, sep="\t", check.names=FALSE)

# Create combined enrichment dotplot
if (nrow(go_data) > 0) {
    # Take top 15 by p-value
    go_top <- head(go_data[order(go_data$pvalue), ], 15)
    
    # Dotplot
    p <- ggplot(go_top, aes(x=Count/Count, y=reorder(Description, -pvalue))) +
        geom_point(aes(size=Count, color=pvalue)) +
        scale_color_gradient(low="red", high="blue") +
        theme_bw() +
        theme(axis.text.y=element_text(size=10)) +
        labs(y="GO Term", x="Gene Count", title="GO Enrichment (Top 15 Terms)",
             color="P-value", size="Gene Count")
    
    ggsave(file.path(opt$output, "enrichment_dotplot.png"), p, width=12, height=8, dpi=300)
    
    # Barplot
    p2 <- ggplot(go_top, aes(x=reorder(Description, -pvalue), y=Count, fill=pvalue)) +
        geom_bar(stat="identity") +
        coord_flip() +
        scale_fill_gradient(low="red", high="blue") +
        theme_bw() +
        theme(axis.text.y=element_text(size=10)) +
        labs(y="Gene Count", x="GO Term", title="GO Enrichment (Top 15 Terms)",
             fill="P-value")
    
    ggsave(file.path(opt$output, "enrichment_barplot.png"), p2, width=12, height=8, dpi=300)
}

cat("Enrichment plots saved to:", opt$output, "\n")
