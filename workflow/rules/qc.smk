# QC Rules - FastQC and MultiQC
# RNA-seq Differential Expression Pipeline

from pathlib import Path

# Directories
QC_DIR = Path("results/qc")
RAW_DIR = Path("data/raw")

# Get sample info
samples_df = pd.read_table("config/config.yaml", comment="#").iloc[:, 0].str.split(": ", expand=True).set_index(0).squeeze().to_dict()
samples = pd.read_table("config/config.yaml").get("samples", "config/samples.tsv")
SAMPLE_LIST = pd.read_table(samples)["sample_id"].tolist()

# Rule: Download FASTQ files
rule download_fastq:
    output:
        fq1 = RAW_DIR / "{sample}_R1.fastq.gz",
        fq2 = RAW_DIR / "{sample}_R2.fastq.gz"
    params:
        accession = lambda w: pd.read_table("config/samples.tsv").set_index("sample_id").loc[w.sample, "accession"],
        method = "fasterq-dump"
    log:
        "logs/download/{sample}.log"
    conda:
        "../envs/sra.yaml"
    shell:
        """
        fasterq-dump {params.accession} -O {RAW_DIR} -e 8 --progress 2>&1 | tee {log}
        # Rename to standard naming
        if [ -f {RAW_DIR}/{params.accession}_1.fastq ]; then
            gzip -c {RAW_DIR}/{params.accession}_1.fastq > {output.fq1}
            rm {RAW_DIR}/{params.accession}_1.fastq
        fi
        if [ -f {RAW_DIR}/{params.accession}_2.fastq ]; then
            gzip -c {RAW_DIR}/{params.accession}_2.fastq > {output.fq2}
            rm {RAW_DIR}/{params.accession}_2.fastq
        fi
        """

# Rule: Subsample FASTQ (demo mode)
rule subsample_fastq:
    input:
        fq1 = RAW_DIR / "{sample}_R1.fastq.gz",
        fq2 = RAW_DIR / "{sample}_R2.fastq.gz"
    output:
        fq1 = temp(RAW_DIR / "{sample}_R1.subset.fastq.gz"),
        fq2 = temp(RAW_DIR / "{sample}_R2.subset.fastq.gz")
    params:
        n_reads = lambda w: config.get("align", {}).get("subsample_reads", 500000),
        seed = 42
    log:
        "logs/subsample/{sample}.log"
    conda:
        "../envs/qc.yaml"
    shell:
        """
        zcat {input.fq1} | head -n $(($(echo {params.n_reads} * 4))) | gzip > {output.fq1}
        zcat {input.fq2} | head -n $(($(echo {params.n_reads} * 4))) | gzip > {output.fq2}
        echo "Subsampled to {params.n_reads} reads per file" > {log}
        """

# Rule: Run FastQC
rule fastqc:
    input:
        fq = "data/raw/{sample}_{direction}.fastq.gz"
    output:
        html = QC_DIR / "fastqc/{sample}_{direction}_fastqc.html",
        zip = QC_DIR / "fastqc/{sample}_{direction}_fastqc.zip"
    params:
        outdir = QC_DIR / "fastqc",
        threads = 4
    log:
        "logs/fastqc/{sample}_{direction}.log"
    conda:
        "../envs/qc.yaml"
    shell:
        "fastqc {input.fq} -o {params.outdir} -t {params.threads} -q 2>&1 | tee {log}"

# Rule: Run MultiQC
rule multiqc:
    input:
        expand(QC_DIR / "fastqc/{sample}_R1_fastqc.zip", sample=SAMPLE_LIST) + \
        expand(QC_DIR / "fastqc/{sample}_R2_fastqc.zip", sample=SAMPLE_LIST) + \
        expand(ALIGN_DIR / "{sample}/Log.final.out", sample=SAMPLE_LIST)
    output:
        report = QC_DIR / "multiqc_report.html"
    params:
        indir = "results/qc",
        outdir = QC_DIR
    log:
        "logs/multiqc.log"
    conda:
        "../envs/qc.yaml"
    shell:
        "multiqc {params.indir} -o {params.outdir} -n multiqc_report.html 2>&1 | tee {log}"

# Rule: Get raw FASTQ paths (handles demo mode)
def get_fastq_input(wildcards):
    """Get appropriate FASTQ input based on demo mode"""
    sample_row = pd.read_table("config/samples.tsv").set_index("sample_id").loc[wildcards.sample]
    
    if config.get("demo", False) and config.get("align", {}).get("subsample_reads", 0) > 0:
        fq1 = RAW_DIR / f"{wildcards.sample}_R1.subset.fastq.gz"
        fq2 = RAW_DIR / f"{wildcards.sample}_R2.subset.fastq.gz"
    else:
        fq1 = RAW_DIR / f"{wildcards.sample}_R1.fastq.gz"
        fq2 = RAW_DIR / f"{wildcards.sample}_R2.fastq.gz"
    
    if pd.notna(sample_row.get("fastq_2")):
        return {"fq1": fq1, "fq2": fq2}
    else:
        return {"fq": fq1}

# Rule: Download reference genome
rule download_reference:
    output:
        fasta = "resources/references/Drosophila_melanogaster.BDGP6.22.dna.toplevel.fa.gz",
        gtf = "resources/references/Drosophila_melanogaster.BDGP6.22.98.gtf.gz"
    params:
        fasta_url = config["reference"]["genome_fasta"],
        gtf_url = config["reference"]["gtf"],
        outdir = "resources/references"
    log:
        "logs/download_reference.log"
    shell:
        """
        mkdir -p {params.outdir}
        wget -O {output.fasta} {params.fasta_url} 2>&1 | tee {log}
        wget -O {output.gtf} {params.gtf_url} 2>&1 | tee -a {log}
        """

# Rule: Build STAR index
rule build_star_index:
    input:
        fasta = "resources/references/Drosophila_melanogaster.BDGP6.22.dna.toplevel.fa.gz",
        gtf = "resources/references/Drosophila_melanogaster.BDGP6.22.98.gtf.gz"
    output:
        index_dir = directory(GENOME_DIR)
    params:
        genome_dir = GENOME_DIR,
        sjdb_overhang = 100,
        threads = 8
    log:
        "logs/star_index.log"
    conda:
        "../envs/star.yaml"
    shell:
        """
        mkdir -p {params.genome_dir}
        STAR --runMode genomeGenerate \
             --genomeDir {params.genome_dir} \
             --genomeFastaFiles {input.fasta} \
             --sjdbGTFfile {input.gtf} \
             --sjdbOverhang {params.sjdb_overhang} \
             --runThreadN {params.threads} \
             2>&1 | tee {log}
        """
