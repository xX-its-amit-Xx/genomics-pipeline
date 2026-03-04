rule enrich:
    input:
        res = "results/deseq2/deseq2_results.csv"
    output:
        enrichment = "results/enrichment/enrichment_results.csv"
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript workflow/scripts/enrichment.R {input.res} {output.enrichment}
        """

rule plots:
    input:
        res = "results/deseq2/deseq2_results.csv",
        vst = "results/deseq2/vst_counts.csv",
        enrichment = "results/enrichment/enrichment_results.csv",
        samples = config["samples"] if not config.get("is_demo", False) else config["demo_samples"]
    output:
        pca = "results/figures/pca_plot.png",
        volcano = "results/figures/volcano_plot.png",
        heatmap = "results/figures/heatmap.png",
        enrich_plot = "results/figures/enrichment_dotplot.png"
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript workflow/scripts/plots.R {input.res} {input.vst} {input.enrichment} {input.samples} results/figures
        """
