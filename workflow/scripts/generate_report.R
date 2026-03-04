#!/usr/bin/env Rscript
# Generate HTML Report
# RNA-seq Pipeline

library(rmarkdown)
library(optparse)

# Parse arguments
option_list <- list(
    make_option(c("-o", "--output"), type="character", help="Output HTML file"),
    make_option(c("-t", "--title"), type="character", help="Report title"),
    make_option(c("-d", "--dataset"), type="character", help="Dataset name"),
    make_option(c("-a", "--accession"), type="character", help="Dataset accession")
)

opt <- parse_args(OptionParser(option_list=option_list))

# Create Rmd content
rmd_content <- '
---
title: "RNA-seq Differential Expression Analysis Report"
author: "Computational Biology Team"
date: "`r Sys.Date()`"
output:
  html_document:
    theme: cosmo
    toc: true
    toc_float: true
    code_folding: hide
---

```{r setup, include=FALSE}
library(ggplot2)
library(rmarkdown)
library(DT)

# Load results
results <- read.table("results/deseq2/results.tsv", header=TRUE, row.names=1)
vst_data <- read.table("results/deseq2/vst_transformed.txt", header=TRUE, row.names=1)
go_enrich <- read.table("results/enrichment/go_enrichment.tsv", header=TRUE, sep="\\t")
kegg_enrich <- read.table("results/enrichment/kegg_enrichment.tsv", header=TRUE, sep="\\t")
samples <- read.table("config/samples.tsv", header=TRUE)
```

# Introduction

## Dataset Overview

This analysis uses the **Pasilla Dataset (GSE18508)**, a classic Drosophila melanogaster RNA-seq dataset studying the effect of Pasilla (PS) knockdown by RNAi. Pasilla is a splicing regulator that plays important roles in neuronal development and function.

## Experimental Design

- **Species**: Drosophila melanogaster (dm6)
- **Conditions**: Treatment (pasilla knockdown) vs Control (untreated)
- **Samples**: `r nrow(samples)` samples (`r sum(samples$condition=="treated")` treated, `r sum(samples$condition=="control")` control)
- **Sequencing**: Paired-end RNA-seq

## Methods Summary

1. **Quality Control**: FastQC + MultiQC for read quality assessment
2. **Alignment**: STAR aligner to dm6 reference genome
3. **Quantification**: featureCounts for gene-level read counting
4. **Differential Expression**: DESeq2 (Wald test, FDR < 0.05, |log2FC| > 1)
5. **Enrichment Analysis**: clusterProfiler for GO and KEGG pathway analysis
6. **Visualization**: PCA, volcano plot, heatmap, and enrichment plots

---

# Results

## Quality Control

MultiQC report generated at `results/qc/multiqc_report.html`

## Differential Expression

### Summary Statistics

```{r, echo=FALSE}
sig_genes <- subset(results, padj < 0.05 & abs(log2FoldChange) > 1)
cat("- Total genes tested:", nrow(results), "\\n")
cat("- Significant genes (FDR < 0.05, |log2FC| > 1):", nrow(sig_genes), "\\n")
cat("- Up-regulated:", sum(sig_genes$log2FoldChange > 0, na.rm=TRUE), "\\n")
cat("- Down-regulated:", sum(sig_genes$log2FoldChange < 0, na.rm=TRUE), "\\n")
```

### Top Differentially Expressed Genes

```{r, echo=FALSE}
sig_genes_sorted <- sig_genes[order(sig_genes$padj), ]
top_genes <- head(sig_genes_sorted, 20)
datatable(as.data.frame(top_genes[, c("log2FoldChange", "pvalue", "padj", "symbol")]), 
          options = list(pageLength = 10))
```

## Enrichment Analysis

### GO Enrichment

```{r, echo=FALSE}
if (nrow(go_enrich) > 0) {
  cat("Top enriched GO terms:\\n")
  go_top <- head(go_enrich[order(go_enrich$pvalue), ], 10)
  print(go_top[, c("Description", "pvalue", "Count")])
}
```

### KEGG Pathway Enrichment

```{r, echo=FALSE}
if (nrow(kegg_enrich) > 0) {
  cat("Top enriched KEGG pathways:\\n")
  kegg_top <- head(kegg_enrich[order(kegg_enrich$pvalue), ], 10)
  print(kegg_top[, c("Description", "pvalue", "Count")])
}
```

## Figures

### PCA Plot

![PCA](results/figures/pca.png)

### Volcano Plot

![Volcano Plot](results/figures/volcano.png)

### Heatmap of Top DE Genes

![Heatmap](results/figures/heatmap.png)

### Enrichment Dotplot

![Enrichment](results/figures/enrichment_dotplot.png)

---

# What We Learned

## Top Up/Down Regulated Genes

Based on the differential expression analysis, we identified genes significantly differentially expressed between pasilla knockdown and control conditions. The top upregulated and downregulated genes provide insights into the biological functions affected by Pasilla knockdown.

## Enriched Pathways

The enrichment analysis revealed several significantly enriched GO terms and KEGG pathways. These findings suggest involvement of specific biological processes, molecular functions, and cellular components affected by Pasilla depletion.

## Batch Effects and Caveats

- Sample variability was assessed via PCA
- The experimental design includes biological replicates for each condition
- Any visible batch effects should be noted in the PCA plot

---

# Limitations & Next Steps

## Current Limitations

1. **Sample Size**: Limited number of replicates (3-4 per condition)
2. **Read Depth**: May limit detection of low-expressed genes
3. **Genome Annotation**: Relies on existing gene annotations

## Recommended Next Steps

1. Increase sample size for more robust statistical power
2. Validate key findings with qRT-PCR
3. Perform pathway-level analysis using GSEA
4. Consider alternative splicing analysis given Pasilla is a splicing regulator
5. Integrate with protein-protein interaction networks

---

# Reproducibility

## Software Versions

- **Snakemake**: 7.25.0
- **STAR**: 2.7.9a
- **featureCounts**: 2.0.1
- **DESeq2**: 1.38.3
- **clusterProfiler**: 4.6.2

## Citation

Brooks AN, et al. (2011) Conservation of an RNA regulatory map between Drosophila and mammals. Genome Res. 21(2):193-202. doi:10.1101/gr.108662.110
'

# Write Rmd file
writeLines(rmd_content, "pipeline_report.Rmd")

# Render report
render("pipeline_report.Rmd", output_file=opt$output)

cat("Report generated:", opt$output, "\n")
