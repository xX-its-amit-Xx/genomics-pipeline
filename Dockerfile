FROM ubuntu:22.04

LABEL maintainer="Computational Biology Team"
LABEL description="RNA-seq Differential Expression Pipeline"

# Set environment variables
ENV DEBIAN_FRONTEND=noninteractive
ENV LANG=C.UTF-8
ENV LC_ALL=C.UTF-8

# Install system dependencies
RUN apt-get update && apt-get install -y \
    wget \
    curl \
    git \
    vim \
    default-jre \
    gnupg \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Install Miniconda
RUN wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O /tmp/miniconda.sh && \
    bash /tmp/miniconda.sh -b -p /opt/conda && \
    rm /tmp/miniconda.sh

# Add conda to PATH
ENV PATH=/opt/conda/bin:$PATH

# Set working directory
WORKDIR /data

# Copy environment files
COPY environment.yml /data/
COPY workflow/envs/*.yaml /data/workflow/envs/

# Create conda environment
RUN conda env create -f /data/environment.yml

# Activate environment
ENV PATH=/opt/conda/envs/rna-seq-pipeline/bin:$PATH

# Copy pipeline files
COPY . /data/

# Create directories
RUN mkdir -p data/raw results logs resources/references

# Set permissions
RUN chmod -R 755 /data

# Default command
CMD ["/bin/bash"]
