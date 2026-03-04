rule star_align:
    input:
        r1 = "resources/reads/{sample}_1.fastq.gz" if not config.get("is_demo", False) else "resources/reads/{sample}_sub_1.fastq.gz",
        r2 = "resources/reads/{sample}_2.fastq.gz" if not config.get("is_demo", False) else "resources/reads/{sample}_sub_2.fastq.gz",
        index = "resources/references/star_index"
    output:
        bam = "results/align/{sample}Aligned.sortedByCoord.out.bam"
    threads: 8
    conda:
        "../envs/star.yaml"
    shell:
        """
        STAR --runThreadN {threads} \\
             --genomeDir {input.index} \\
             --readFilesIn {input.r1} {input.r2} \\
             --readFilesCommand zcat \\
             --outFileNamePrefix results/align/{wildcards.sample} \\
             --outSAMtype BAM SortedByCoordinate \\
             --outFilterMultimapNmax 20 \\
             --alignSJoverhangMin 8 \\
             --alignSJDBoverhangMin 1 \\
             --outFilterMismatchNmax 999 \\
             --outFilterMismatchNoverReadLmax 0.04 \\
             --alignIntronMin 20 \\
             --alignIntronMax 1000000 \\
             --alignMatesGapMax 1000000
        """
