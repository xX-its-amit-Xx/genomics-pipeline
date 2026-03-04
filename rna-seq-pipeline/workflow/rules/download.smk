rule get_genome:
    output:
        fasta = "resources/references/genome.fa",
        gtf = "resources/references/genome.gtf"
    shell:
        """
        wget -O resources/references/genome.fa.gz {config[genome][fasta_url]}
        wget -O resources/references/genome.gtf.gz {config[genome][gtf_url]}
        gunzip resources/references/genome.fa.gz
        gunzip resources/references/genome.gtf.gz
        """

rule star_index:
    input:
        fasta = "resources/references/genome.fa",
        gtf = "resources/references/genome.gtf"
    output:
        index_dir = directory("resources/references/star_index")
    conda:
        "../envs/star.yaml"
    threads: 8
    shell:
        """
        mkdir -p {output.index_dir}
        STAR --runThreadN {threads} --runMode genomeGenerate --genomeDir {output.index_dir} --genomeFastaFiles {input.fasta} --sjdbGTFfile {input.gtf} --sjdbOverhang 99
        """

rule download_fastq:
    output:
        r1 = "resources/reads/{sample}_1.fastq.gz",
        r2 = "resources/reads/{sample}_2.fastq.gz"
    params:
        accession = lambda wildcards: samples.loc[wildcards.sample, "run_accession"]
    conda:
        "../envs/qc.yaml"
    shell:
        """
        fasterq-dump --split-files --gzip --outdir resources/reads {params.accession}
        mv resources/reads/{params.accession}_1.fastq.gz {output.r1}
        mv resources/reads/{params.accession}_2.fastq.gz {output.r2}
        """

rule subsample_fastq:
    input:
        r1 = "resources/reads/{sample}_1.fastq.gz",
        r2 = "resources/reads/{sample}_2.fastq.gz"
    output:
        r1 = "resources/reads/{sample}_sub_1.fastq.gz",
        r2 = "resources/reads/{sample}_sub_2.fastq.gz"
    params:
        reads = config.get("demo_reads", 100000)
    conda:
        "../envs/qc.yaml"
    shell:
        """
        seqtk sample -s100 {input.r1} {params.reads} | gzip > {output.r1}
        seqtk sample -s100 {input.r2} {params.reads} | gzip > {output.r2}
        """
