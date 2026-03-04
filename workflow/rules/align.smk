# Alignment Rules - STAR
# RNA-seq Differential Expression Pipeline

from pathlib import Path

ALIGN_DIR = Path("results/align")
RAW_DIR = Path("data/raw")
GENOME_DIR = config["reference"]["genome_dir"]

# Get sample list
SAMPLE_LIST = pd.read_table("config/samples.tsv")["sample_id"].tolist()

# Rule: Align reads with STAR
rule star_align:
    input:
        fq1 = "data/raw/{sample}_R1.fastq.gz",
        fq2 = "data/raw/{sample}_R2.fastq.gz",
        index = GENOME_DIR
    output:
        bam = ALIGN_DIR / "{sample}/Aligned.sortedByCoord.out.bam",
        log = ALIGN_DIR / "{sample}/Log.final.out",
        sj = ALIGN_DIR / "{sample}/SJ.out.tab"
    params:
        genome_dir = GENOME_DIR,
        outprefix = ALIGN_DIR / "{sample}/",
        star_opts = config.get("align", {}),
        threads = 8
    log:
        "logs/star/{sample}.log"
    conda:
        "../envs/star.yaml"
    shell:
        """
        STAR --genomeDir {params.genome_dir} \
             --readFilesIn {input.fq1} {input.fq2} \
             --outFileNamePrefix {params.outprefix} \
             --outSAMtype BAM SortedByCoordinate \
             --quantMode GeneCounts \
             --runThreadN {params.threads} \
             --outFilterMultimapNmax 20 \
             --outFilterMismatchNmax 10 \
             --alignSJDBoverhangMin 1 \
             --alignIntronMin 20 \
             --alignIntronMax 1000000 \
             --alignMatesGapMax 1000000 \
             --readFilesCommand zcat \
             2>&1 | tee {log}
        """

# Rule: Index BAM file
rule index_bam:
    input:
        bam = ALIGN_DIR / "{sample}/Aligned.sortedByCoord.out.bam"
    output:
        bai = ALIGN_DIR / "{sample}/Aligned.sortedByCoord.out.bam.bai"
    log:
        "logs/index/{sample}.log"
    conda:
        "../envs/star.yaml"
    shell:
        "samtools index {input.bam} 2>&1 | tee {log}"

# Rule: Alignment summary (for MultiQC)
rule alignment_summary:
    input:
        log = ALIGN_DIR / "{sample}/Log.final.out"
    output:
        txt = ALIGN_DIR / "{sample}/alignment_summary.txt"
    shell:
        """
        grep "Number of input reads" {input.log} | awk '{{print "input_reads:", $NF}}' > {output.txt}
        grep "Uniquely mapped reads %" {input.log} | awk '{{print "unique_map_pct:", $NF}}' >> {output.txt}
        grep "Average mapped length" {input.log} | awk '{{print "avg_mapped_length:", $NF}}' >> {output.txt}
        """
