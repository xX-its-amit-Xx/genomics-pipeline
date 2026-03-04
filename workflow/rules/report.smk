# Report Rules - HTML Report Generation
# RNA-seq Differential Expression Pipeline

from pathlib import Path

REPORT_DIR = Path("results/report")
FIGURES_DIR = Path("results/figures")

# Rule: Generate HTML report
rule generate_report:
    input:
        results = "results/deseq2/results.tsv",
        vst = "results/deseq2/vst_transformed.txt",
        go = "results/enrichment/go_enrichment.tsv",
        kegg = "results/enrichment/kegg_enrichment.tsv",
        pca = "results/figures/pca.png",
        volcano = "results/figures/volcano.png",
        heatmap = "results/figures/heatmap.png",
        enrich = "results/figures/enrichment_dotplot.png",
        samples = "config/samples.tsv"
    output:
        report = REPORT_DIR / "pipeline_report.html"
    params:
        title = config.get("report", {}).get("title", "RNA-seq Differential Expression Analysis"),
        author = config.get("report", {}).get("author", "Computational Biology Team"),
        dataset_name = config.get("dataset", {}).get("name", "pasilla"),
        dataset_accession = config.get("dataset", {}).get("accession", "GSE18508")
    log:
        "logs/report.log"
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/generate_report.R"

# Rule: Generate all plots
rule generate_plots:
    input:
        vst = "results/deseq2/vst_transformed.txt",
        results = "results/deseq2/results.tsv",
        samples = "config/samples.tsv"
    output:
        pca = FIGURES_DIR / "pca.png",
        volcano = FIGURES_DIR / "volcano.png",
        heatmap = FIGURES_DIR / "heatmap.png"
    params:
        config = config.get("plots", {})
    log:
        "logs/plots.log"
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/plots.R"

# Rule: Generate enrichment plots
rule generate_enrichment_plots:
    input:
        go = "results/enrichment/go_enrichment.tsv",
        kegg = "results/enrichment/kegg_enrichment.tsv"
    output:
        dotplot = FIGURES_DIR / "enrichment_dotplot.png",
        barplot = FIGURES_DIR / "enrichment_barplot.png"
    params:
        config = config.get("plots", {}).get("enrichment", {})
    log:
        "logs/enrichment_plots.log"
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/enrichment_plots.R"
