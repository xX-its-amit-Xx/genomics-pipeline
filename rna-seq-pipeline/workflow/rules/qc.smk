rule fastqc:
    input:
        r1 = "resources/reads/{sample}_1.fastq.gz" if not config.get("is_demo", False) else "resources/reads/{sample}_sub_1.fastq.gz",
        r2 = "resources/reads/{sample}_2.fastq.gz" if not config.get("is_demo", False) else "resources/reads/{sample}_sub_2.fastq.gz"
    output:
        html1 = "results/qc/fastqc/{sample}_1_fastqc.html",
        zip1 = "results/qc/fastqc/{sample}_1_fastqc.zip",
        html2 = "results/qc/fastqc/{sample}_2_fastqc.html",
        zip2 = "results/qc/fastqc/{sample}_2_fastqc.zip"
    conda:
        "../envs/qc.yaml"
    shell:
        """
        fastqc {input.r1} {input.r2} -o results/qc/fastqc/
        """

rule multiqc:
    input:
        expand("results/qc/fastqc/{sample}_{read}_fastqc.zip", sample=SAMPLES, read=["1", "2"])
    output:
        "results/qc/multiqc_report.html"
    conda:
        "../envs/qc.yaml"
    shell:
        """
        multiqc results/qc/fastqc/ -o results/qc/
        """
