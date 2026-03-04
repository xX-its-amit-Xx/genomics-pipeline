# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2024-05-20
### Added
- Initial release of the RNA-Seq Differential Expression Pipeline.
- Snakemake workflow for automated end-to-end analysis (QC, Alignment, Quantification, DE, Enrichment).
- Config-driven design using `config/config.yaml` and `config/samples.tsv`.
- Support for "demo mode" to subsample fastq files for rapid testing and CI.
- Conda environment definitions for isolated execution of each pipeline step.
- Automated generation of publication-ready figures (PCA, Volcano, Heatmap, Enrichment).
- RMarkdown script for generating a final, summarized HTML report.
- SLURM profile for HPC cluster execution.
- GitHub Actions CI workflow for smoke testing.
- Documentation including README, CHANGELOG, and CITATION.cff.
