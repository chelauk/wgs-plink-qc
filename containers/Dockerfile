FROM continuumio/miniconda3:24.11.1-0

LABEL org.opencontainers.image.title="wgs-plink-qc"
LABEL org.opencontainers.image.description="WGS cohort characterisation using PLINK2"

RUN conda install -y \
    --override-channels \
    --strict-channel-priority \
    -c conda-forge \
    -c bioconda \
    plink2=2.0.0b1.post4 \
    bcftools \
    htslib \
    python=3.12 \
    numpy \
    pandas \
    scipy \
    matplotlib \
    && conda clean -afy

ENV MPLBACKEND=Agg
ENV PYTHONUNBUFFERED=1

RUN plink2 --version \
    && bcftools --version \
    && python3 --version \
    && conda list --explicit > /opt/software-versions.txt

WORKDIR /workspace
