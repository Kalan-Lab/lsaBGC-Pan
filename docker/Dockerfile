# This code is adapted from BiG-SCAPE's Dockerfile - if you are using lsaBGC-Pan - you should definitely check out
# BiG-SCAPE/CORASON incase it suites your needs better (https://www.nature.com/articles/s41589-019-0400-9) - eg.
# you are interested in clustering diverse gene-clusters based on protein domain simlarity or are interested
# in investigating the variability of contexts for a single reference gene! 

# Several bioconda dependencies (e.g. glmnet_py for pyseer, edlib) are only built for linux-64, so the image is
# always built for amd64 (it runs emulated on arm64 hosts, such as Apple Silicon Macs).
FROM --platform=linux/amd64 continuumio/miniconda3
LABEL maintainer="Rauf Salamzade - Kalan Lab, UW-Madison"

WORKDIR /usr/src
SHELL ["/bin/bash", "-c"]

# Create the conda environment with lsaBGC-Pan (from bioconda) and Panaroo (optional, for --use-panaroo).
# GECCO is pinned to 0.10.1 because the bioconda builds of GECCO 0.10.2 and 0.10.3 (build 0) declare
# pyhmmer <0.12 but require pyhmmer 0.12, which conflicts with zol's pyhmmer 0.11.4 pin.
RUN apt-get update && apt-get install -y git wget gcc && \
    conda install -n base conda-libmamba-solver && conda config --set solver libmamba && \
    conda create -p /usr/src/lsaBGC_conda_env/ -c conda-forge -c bioconda lsabgc=1.2.0 gecco=0.10.1 panaroo && \
    conda clean --all -y && \
    echo "source activate /usr/src/lsaBGC_conda_env/" > ~/.bashrc && source ~/.bashrc && \
    apt-get clean -y && apt-get autoclean -y && apt-get autoremove -y && \
    rm -rf /var/lib/apt/lists/*

# Set env variables and download minimal databases (Pfam, PGAP HMMs, MIBiG, and ISfinder)
ENV PATH=/usr/src/lsaBGC_conda_env/bin:$PATH
ENV ZOL_EXEC_PATH=/usr/src/lsaBGC_conda_env/bin/
ENV ZOL_DATA_PATH=/usr/src/lsaBGC_conda_env/share/zol/db/
ENV BOFASA_DB_PATH=/usr/src/lsaBGC_conda_env/share/bofasa/db/
# zol's minimal lsaBGC databases + ISfinder for bofasa (bofasa links to zol's Pfam instead of a second copy)
RUN mkdir -p ${ZOL_DATA_PATH} ${BOFASA_DB_PATH} && lsaBGC-Pan setup --minimal -y && \
    chmod 777 /home
USER 1000:1000
RUN mkdir /home/input /home/output
WORKDIR /home
ENV LANG=C.UTF-8
ENV LC_ALL=C.UTF-8

ENTRYPOINT ["lsaBGC-Pan"]
CMD ["--help"]
