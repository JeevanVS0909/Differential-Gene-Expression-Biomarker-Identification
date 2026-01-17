FROM ubuntu:22.04
ENV DEBIAN_FRONTEND=noninteractive
ENV PATH="/usr/local/bin:$PATH" LC_ALL=C.UTF-8

# Install system dependencies
RUN apt-get update && apt-get install -y \
    python3 python3-pip default-jre wget unzip gcc git build-essential \
    zlib1g-dev libbz2-dev liblzma-dev libncurses5-dev libncursesw5-dev \
    libcurl4-openssl-dev curl r-base r-base-dev samtools fastqc hisat2 && \
    apt-get clean

# Install featureCounts v2.0.6
RUN wget https://downloads.sourceforge.net/project/subread/subread-2.0.6/subread-2.0.6-Linux-x86_64.tar.gz && \
    tar -xzvf subread-2.0.6-Linux-x86_64.tar.gz && \
    cp subread-2.0.6-Linux-x86_64/bin/featureCounts /usr/local/bin/ && \
    chmod +x /usr/local/bin/featureCounts && \
    rm -rf subread-2.0.6*

# Install Python packages
RUN pip3 install pandas

# Install Trimmomatic
RUN mkdir -p /opt/trimmomatic && cd /opt/trimmomatic && \
    wget http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/Trimmomatic-0.39.zip && \
    unzip Trimmomatic-0.39.zip && \
    cp Trimmomatic-0.39/*.jar trimmomatic.jar && \
    cp -r Trimmomatic-0.39/adapters . && \
    cp trimmomatic.jar /usr/local/bin/trimmomatic.jar && \
    chmod +x /usr/local/bin/trimmomatic.jar && \
    rm -rf Trimmomatic-0.39.zip Trimmomatic-0.39

# Add wrapper for Trimmomatic
RUN printf '#!/bin/sh\njava -jar /usr/local/bin/trimmomatic.jar "$@"\n' > /usr/local/bin/trimmomatic && \
    chmod +x /usr/local/bin/trimmomatic

# Copy R pipeline script into container
COPY deseq2_pipeline.R /workdir/deseq2_pipeline.R

# Set working directory
WORKDIR /workdir

# Install R packages
RUN Rscript -e "install.packages('BiocManager', repos='http://cran.rstudio.com/')" && \
    Rscript -e "BiocManager::install(c('DESeq2', 'readxl', 'biomaRt', 'EnhancedVolcano', 'pheatmap', \
    'org.Hs.eg.db', 'clusterProfiler', 'ReactomePA', 'glmnet', 'ggplot2', 'Rtsne', 'STRINGdb'))"

# Default command
CMD ["Rscript", "deseq2_pipeline.R"]
