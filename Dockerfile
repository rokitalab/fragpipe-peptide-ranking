FROM rocker/tidyverse:4.4.0

LABEL maintainer="Jo Lynne Rokita (jrokita@childrensnational.org)"

#########################################
# System dependencies
#########################################
RUN apt-get update && apt-get install -y --no-install-recommends \
    apt-utils \
    dialog

RUN apt-get update -qq && apt-get install -y --no-install-recommends \
    bedtools \
    cpanminus \
    curl \
    bzip2 \
    libbz2-dev \
    liblzma-dev \
    libreadline-dev \
    libgdal-dev \
    libudunits2-dev \
    libmagick++-dev \
    zlib1g \
    man-db \
    fuse \       
    tree \
    vim \
    && rm -rf /var/lib/apt/lists/*

#########################################
# Install Seven Bridges Filesystem (sbfs)
#########################################
RUN curl -sSf https://igor.sbgenomics.com/downloads/sbfs/install.sh | sh

#########################################
# Ensure sbfs is on PATH
#########################################
ENV PATH="/usr/local/bin:/root/.local/bin:${PATH}"

#########################################
# R / Bioconductor setup
#########################################
RUN R -e "install.packages('BiocManager', dependencies=TRUE)"
RUN R -e "BiocManager::install(version = '3.19', ask = FALSE)"

RUN R -e 'BiocManager::install(c( \
  "circlize", \
  "ComplexHeatmap", \
  "data.table", \
  "DT", \
  "ggbeeswarm", \
  "ggdist", \
  "ggforce", \
  "gghalves", \
  "ggpattern", \
  "ggplot2", \
  "ggsci", \
  "ggthemes", \
  "gtools", \
  "optparse", \
  "RColorBrewer", \
  "RSQLite", \
  "readxl", \
  "openxlsx", \
  "R.utils", \
  "tidytext", \
  "UpSetR", \
  "writexl", \
  "xml2" \
))'

RUN R -e "remotes::install_github('clauswilke/colorblindr', ref = '1ac3d4d62dad047b68bb66c06cee927a4517d678', dependencies = TRUE)"
RUN R -e "remotes::install_github('thomasp85/patchwork', ref = '1cb732b129ed6a65774796dc1f618558c7498b66')"

WORKDIR /rocker-build/
