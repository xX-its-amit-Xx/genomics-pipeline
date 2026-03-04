rule report:
    input:
        pca = "results/figures/pca_plot.png",
        volcano = "results/figures/volcano_plot.png",
        heatmap = "results/figures/heatmap.png",
        enrich_plot = "results/figures/enrichment_dotplot.png"
    output:
        html = "results/report/report.html"
    conda:
        "../envs/r.yaml"
    shell:
        """
        cp workflow/scripts/report.Rmd results/report/
        Rscript -e "rmarkdown::render('results/report/report.Rmd', output_file='report.html')"
        """
