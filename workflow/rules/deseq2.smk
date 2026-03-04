# Differential Expression Rules - DESeq2
# RNA-seq Differential Expression Pipeline

from pathlib import Path

DESEQ2_DIR = Path("results/deseq2")
COUNTS_DIR = Path("results/counts")

# Rule: Run DESeq2 analysis
rule deseq2_analysis:
    input:
        counts = COUNTS_DIR / "counts.txt",
        samples = "config/samples.tsv"
    output:
        results = DESEQ2_DIR / "results.tsv",
        vst = DESEQ2_DIR / "vst_transformed.txt",
        rds = DESEQ2_DIR / "dds.rds",
        sig_genes = DESEQ2_DIR / "significant_genes.tsv"
    params:
        config = config.get("deseq2", {}),
        design = config.get("deseq2", {}).get("design", "~ condition"),
        alpha = config.get("deseq2", {}).get("alpha", 0.05),
        lfc = config.get("deseq2", {}).get("lfc_threshold", 1)
    log:
        "logs/deseq2.log"
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/deseq2_analysis.R"

# Rule: Generate normalized counts
rule normalized_counts:
    input:
        rds = DESEQ2_DIR / "dds.rds"
    output:
        norm_counts = DESEQ2_DIR / "normalized_counts.tsv"
    log:
        "logs/normalized_counts.log"
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/normalized_counts.R"
