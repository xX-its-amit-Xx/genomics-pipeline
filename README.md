# RNA-seq Differential Expression Pipeline

A reproducible, production-grade RNA-seq differential expression pipeline using Snakemake. Designed for Dana-Farber/Broad computational biology labs, running locally and on HPC clusters (SLURM).

## Overview

This pipeline performs end-to-end RNA-seq analysis:
- **Quality Control**: FastQC + MultiQC for read quality assessment
- **Alignment**: STAR aligner to reference genome
- **Quantification**: featureCounts for gene-level read counting
- **Differential Expression**: DESeq2 for statistical analysis
- **Enrichment Analysis**: clusterProfiler for GO/KEGG enrichment
- **Visualization**: Publication-ready figures (PCA, volcano, heatmap, enrichment plots)
- **Reporting**: HTML report summarizing methods and results

## Dataset

**Pasilla Dataset (GSE18508)** - Drosophila melanogaster RNAi knockdown experiment
- **Biological Question**: Identify genes regulated by Pasilla (a splicing regulator) in Drosophila S2 cells
- **Conditions**: Treatment (pasilla knockdown) vs Control (untreated)
- **Samples**: 4 treated, 3 control (paired-end data)
- **Reference**: Drosophila melanogaster dm6

**Citation**: Brooks AN, et al. (2011) Conservation of an RNA regulatory map between Drosophila and mammals. Genome Res. 21(2):193-202. doi:10.1101/gr.108662.110

## Quickstart

### Local Execution (Conda)

```bash
# 1. Clone and enter repository
git clone https://github.com/yourusername/rna-seq-pipeline.git
cd rna-seq-pipeline

# 2. Create conda environment
conda env create -f environment.yml
conda activate rna-seq-pipeline

# 3. Run dry-run to verify pipeline
snakemake -n

# 4. Run full pipeline
snakemake --use-conda -j 8
```

### Docker Execution

```bash
# Build and run
docker build -t rna-seq-pipeline .
docker run -v $(pwd):/data rna-seq-pipeline snakemake --use-conda -j 8
```

### SLURM HPC Execution

```bash
# Submit full pipeline
snakemake --profile profiles/slurm -j 100

# Or with specific resources
snakemake --profile profiles/slurm --resources mem_gb=64 -j 100
```

## Pipeline Diagram

```
┌─────────────┐    ┌─────────────┐    ┌─────────────┐
│   FASTQ     │───▶│   FastQC    │───▶│  MultiQC    │
│  (download) │    │             │    │  (report)   │
└─────────────┘    └─────────────┘    └─────────────┘
                                              │
                                              ▼
┌─────────────┐    ┌─────────────┐    ┌─────────────┐
│  feature    │◀───│    STAR     │◀───│   Download  │
│  Counts     │    │  Alignment  │    │  Reference  │
└─────────────┘    └─────────────┘    └─────────────┘
       │
       ▼
┌─────────────┐    ┌─────────────┐    ┌─────────────┐
│   DESeq2    │───▶│ Enrichment  │───▶│   Plots     │
│   (DE)      │    │   (GO/KEGG) │    │  (figures)  │
└─────────────┘    └─────────────┘    └─────────────┘
                                              │
                                              ▼
                                       ┌─────────────┐
                                       │    HTML     │
                                       │   Report    │
                                       └─────────────┘
```

## Output Structure

```
results/
├── qc/                    # FastQC reports
│   └── multiqc_report.html
├── align/                 # STAR alignment logs
├── counts/                # featureCounts output
├── deseq2/                # DESeq2 results
│   ├── results.tsv        # Differential expression table
│   └── vst_transformed.txt
├── enrichment/            # GO/KEGG enrichment results
├── figures/               # Publication-ready figures
│   ├── pca.png
│   ├── volcano.png
│   ├── heatmap.png
│   └── enrichment.png
└── report/
    └── pipeline_report.html
```

## Configuration

Edit `config/config.yaml` to customize:
- Sample sheet path
- Reference genome (species, build, URLs)
- Alignment parameters
- DE thresholds (padj, log2FC)
- Number of top genes for visualization

## Demo Mode

For quick testing, use the demo mode with subsampled reads:

```bash
snakemake --config demo=true -n
snakemake --config demo=true --use-conda -j 4
```

Expected runtime:
- **Demo mode**: ~15-30 minutes (2 samples, subsampled reads)
- **Full mode**: ~1-2 hours (7 samples, full reads)

## Reproducibility

- All tools versioned via conda environments
- Deterministic with fixed random seeds
- Checksums for reference files
- Complete audit trail in Snakemake logs

## Citation

If you use this pipeline, please cite:

1. **Pasilla Dataset**: Brooks AN, et al. (2011) Conservation of an RNA regulatory map between Drosophila and mammals. Genome Res. 21(2):193-202.
2. **DESeq2**: Love MI, Huber W, Anders S (2014) Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol.
3. **clusterProfiler**: Wu T, et al. (2021) clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. Innovation.

## License

MIT License - see LICENSE file

## Authors

- Computational Biology Team, Dana-Farber Cancer Institute
