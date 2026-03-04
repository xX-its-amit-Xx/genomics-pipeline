# Quantification Rules - featureCounts
# RNA-seq Differential Expression Pipeline

from pathlib import Path

COUNTS_DIR = Path("results/counts")
ALIGN_DIR = Path("results/align")

# Get sample list
SAMPLE_LIST = pd.read_table("config/samples.tsv")["sample_id"].tolist()

# Rule: Run featureCounts
rule featurecounts:
    input:
        bams = expand(ALIGN_DIR / "{sample}/Aligned.sortedByCoord.out.bam", sample=SAMPLE_LIST),
        annotation = "resources/references/Drosophila_melanogaster.BDGP6.22.98.gtf.gz"
    output:
        counts = COUNTS_DIR / "counts.txt",
        summary = COUNTS_DIR / "counts.txt.summary"
    params:
        annotation = "resources/references/Drosophila_melanogaster.BDGP6.22.98.gtf.gz",
        paired = "-p -B -C" if config["quantify"]["paired_end"] else "",
        stranded = config["quantify"].get("stranded", 0),
        min_qual = config["quantify"].get("min_qual", 10),
        threads = 8,
        outdir = COUNTS_DIR
    log:
        "logs/featurecounts.log"
    conda:
        "../envs/subread.yaml"
    shell:
        """
        featureCounts -a {params.annotation} \
                       -o {output.counts} \
                       {params.paired} \
                       -Q {params.min_qual} \
                       -s {params.stranded} \
                       -T {params.threads} \
                       {input.bams} \
                       2>&1 | tee {log}
        """

# Rule: Create sample metadata for DESeq2
rule prepare_counts:
    input:
        counts = COUNTS_DIR / "counts.txt"
    output:
        rds = COUNTS_DIR / "counts.rds"
    params:
        samples_file = "config/samples.tsv"
    log:
        "logs/prepare_counts.log"
    conda:
        "../envs/r.yaml"
    script:
        "../scripts/prepare_counts.R"
