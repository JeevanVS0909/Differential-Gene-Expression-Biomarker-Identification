# Differential Gene Expression-Biomarker Identification

This repository provides a complete RNA-seq and DESeq2 pipeline for tumor vs normal analysis, including alignment, quantification, normalization, differential expression, enrichment analysis (GO/KEGG/Reactome), gene signature extraction, volcano plots, and Docker support for reproducible workflows.

# Differential Gene Expression-Biomarker Identification

## Project Overview

This repository provides a **complete RNA-seq and DESeq2 pipeline** for tumor vs normal differential gene expression analysis. It includes:

- Quality control using **FastQC**
- Read trimming with **Trimmomatic**
- Alignment with **HISAT2**
- Quantification using **featureCounts**
- Normalization and gene signature extraction
- Differential expression analysis using **DESeq2**
- Functional enrichment: **GO, KEGG, Reactome**
- Volcano plots and output summaries
- **Docker** support for reproducible workflows

## Folder Structure

D:/Diff Exp/
├── data/ # Input FASTQ and reference genome
├── hisat2_index/ # HISAT2 genome index
├── fastqc_output/ # Raw QC reports
├── fastqc_trimmed_output/ # Trimmed QC reports
├── featurecounts_output/ # Count matrices
├── normalization_output/ # Normalized counts
├── signature_output/ # Top gene signature
├── Outputs/ # DE genes & enrichment results
├── pipeline.py # Python preprocessing & alignment
├── deseq2_pipeline.R # R DESeq2 analysis
├── Dockerfile # Containerized environment
├── .gitignore
└── README.md
