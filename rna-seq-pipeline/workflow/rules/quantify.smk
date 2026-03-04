rule featureCounts:
    input:
        bams = expand("results/align/{sample}Aligned.sortedByCoord.out.bam", sample=SAMPLES),
        gtf = "resources/references/genome.gtf"
    output:
        counts = "results/counts/all_counts.txt",
        summary = "results/counts/all_counts.txt.summary"
    threads: 4
    conda:
        "../envs/subread.yaml"
    shell:
        """
        featureCounts -T {threads} -p -B -C -a {input.gtf} -o {output.counts} {input.bams}
        """
