# Enrichment Analysis Rules - clusterProfiler
# RNA-seq Differential Expression Pipeline

from pathlib import Path

ENRICH_DIR = Path("results/enrich")
DESEQ2_DIR = Path("results/deseq2")

# Rule: Run GO and KEGG enrichment
rule enrichment_analysis:
    input:
        sig_genes = DESEQ2_DIR / "significant_genes.tsv",
        all_genes = DESEQ2_DIR / "results.tsv"
    output:
        go = ENRICH_DIR / "go_enrichment.tsv",
        kegg = ENRICH_DIR / "kegg_enrichment.tsv",
        go_plot = ENRICH_DIR / "go_dotplot.png",
        kegg_plot = ENRICH_DIR / "kegg_dotplot.png"
    params:
        config = config.get("enrichment", {}),
        organism = config.get("enrichment", {}).get("organism", "fly"),
        pval = config.get("enrichment", {}).get("pvalue_cutoff", 0.05),
        qval = config.get("enrichment", {}).get("qvalue_cutoff", 0.2),
        min_size = config.get("enrichment", {}).get("min_gset_size", 10),
        max_size = config.get("enrichment", {}).get("max_gset_size", 500)
    log:
        "logs/enrichment.log"
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/enrichment.R"

# Rule: Generate enrichment heatmap
rule enrichment_heatmap:
    input:
        go = ENRICH_DIR / "go_enrichment.tsv"
    output:
        plot = ENRICH_DIR / "enrichment_heatmap.png"
    log:
        "logs/enrichment_heatmap.log"
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/enrichment_heatmap.R"
