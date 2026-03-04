FROM mambaorg/micromamba:1.5.1
COPY environment.yml /tmp/env.yaml
RUN micromamba install -y -n base -f /tmp/env.yaml && \
    micromamba clean --all --yes
ENV PATH="/opt/conda/bin:$PATH"
WORKDIR /pipeline
COPY . .
ENTRYPOINT ["micromamba", "run", "-n", "base", "snakemake"]
