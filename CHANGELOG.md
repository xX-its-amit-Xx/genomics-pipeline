# Changelog

All notable changes to this RNA-seq pipeline will be documented in this file.

## [1.0.0] - 2024-01-15

### Added
- Complete Snakemake pipeline for RNA-seq differential expression
- Quality control: FastQC + MultiQC integration
- Alignment: STAR aligner with dm6 reference genome
- Quantification: featureCounts for gene-level counting
- Differential expression: DESeq2 analysis with vst transformation
- Enrichment analysis: clusterProfiler for GO/KEGG
- Visualization: PCA, volcano, heatmap, and enrichment plots
- HTML report generation with Quarto
- SLURM profile for HPC execution
- Docker and Conda environment support
- Demo mode with subsampled reads for quick testing
- CI workflow for smoke testing

### Dataset
- Pasilla dataset (GSE18508): Drosophila melanogaster RNAi knockdown
- 4 treatment (pasilla knockdown) + 3 control samples
- Paired-end RNA-seq data

### Technical
- Config-driven design via config.yaml
- Per-rule conda environments
- Checksum verification for reference files
- Deterministic execution with fixed seeds

## [0.1.0] - 2024-01-01

### Added
- Initial project structure
- Sample sheet template
- Environment configurations
