# RNA-Seq Differential Expression Pipeline

## Scientific Framing

This repository provides an end-to-end, reproducible pipeline for analyzing RNA-seq data, specifically designed for computational biology labs (e.g., Dana-Farber/Broad Institute). The provided default dataset investigates the host transcriptional response to viral infection, comparing Mock-treated vs. Infected human cell lines. By identifying differentially expressed genes and enriched pathways (e.g., immune response, interferon signaling), this analysis helps elucidate the molecular mechanisms underlying infection. The pipeline processes raw FASTQ files through quality control, alignment, quantification, differential expression, and pathway enrichment, culminating in a comprehensive HTML report.

## Quickstart (Local using Conda/Mamba)

1. **Clone the repository:**
   ```bash
   git clone <repo-url> rna-seq-pipeline
   cd rna-seq-pipeline
   ```

2. **Set up the environment:**
   ```bash
   mamba env create -f environment.yml
   conda activate rna-seq-pipeline
   ```

3. **Run the pipeline (Demo Mode):**
   The pipeline defaults to a "demo mode" (`is_demo: true` in `config/config.yaml`) which subsamples reads for a quick execution (< 30 mins on a standard laptop).
   ```bash
   snakemake --use-conda -c 4
   ```

## Quickstart (Docker)

1. **Build the image:**
   ```bash
   docker build -t rna-seq-pipeline .
   ```

2. **Run the container:**
   ```bash
   docker run -v $(pwd):/pipeline rna-seq-pipeline --use-conda -c 4
   ```

## HPC/SLURM Execution

To run this pipeline on a SLURM cluster, use the provided profile:

```bash
snakemake --profile profiles/slurm --use-conda
```

*Note: Ensure you have loaded the necessary modules (e.g., `conda` or `mamba`) before submitting.*

## Output Tour

- `results/qc/multiqc_report.html`: Comprehensive QC metrics for all raw and processed reads.
- `results/align/`: STAR alignment BAM files.
- `results/counts/all_counts.txt`: Gene-level count matrix from featureCounts.
- `results/deseq2/deseq2_results.csv`: Differential expression statistics.
- `results/enrichment/enrichment_results.csv`: Gene Ontology (GO) pathway enrichment results.
- `results/figures/`:
  - `pca_plot.png`: Principal component analysis of samples.
  - `volcano_plot.png`: Volcano plot highlighting top DE genes.
  - `heatmap.png`: Expression heatmap of the top 50 significant genes.
  - `enrichment_dotplot.png`: Top 10 enriched GO terms.
- `results/report/report.html`: Final aggregated RMarkdown report with methods, results, and biological interpretation.

## Reproducibility

- **Config-Driven**: All parameters and sample metadata are stored in `config/config.yaml` and `config/samples.tsv`.
- **Environment Management**: Exact tool versions are pinned in Conda environment files within `workflow/envs/`.
- **Determinism**: Random seeds are set for subsampling (`seqtk sample -s100`).
- **Continuous Integration**: A GitHub Actions workflow (`.github/workflows/ci.yml`) automatically runs a dry-run smoke test on every push.

## Citations

**Dataset:**
- Blanco-Melo, D., et al. (2020). Imbalanced Host Response to SARS-CoV-2 Drives Development of COVID-19. *Cell*. DOI: 10.1016/j.cell.2020.04.026. Data accessed via SRA (e.g., SRR11933250).

**Tools:**
- **Snakemake:** Mölder, F., et al. (2021). Sustainable data analysis with Snakemake. *F1000Research*.
- **STAR:** Dobin, A., et al. (2013). STAR: ultrafast universal RNA-seq aligner. *Bioinformatics*.
- **featureCounts:** Liao, Y., et al. (2014). featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics*.
- **DESeq2:** Love, M. I., et al. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*.
- **clusterProfiler:** Yu, G., et al. (2012). clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS*.
