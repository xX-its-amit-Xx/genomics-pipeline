rule deseq2:
    input:
        counts = "results/counts/all_counts.txt",
        samples = config["samples"] if not config.get("is_demo", False) else config["demo_samples"]
    output:
        results = "results/deseq2/deseq2_results.csv",
        vst = "results/deseq2/vst_counts.csv"
    conda:
        "../envs/r.yaml"
    shell:
        """
        Rscript workflow/scripts/deseq2_analysis.R {input.counts} {input.samples} {output.results} {output.vst}
        """
