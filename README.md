**🧬 Differential Gene Expression-Biomarker Identification**

This repository provides a complete RNA-seq and DESeq2 pipeline for tumor vs normal analysis, including alignment, quantification, normalization, differential expression, enrichment analysis (GO/KEGG/Reactome), gene signature extraction, volcano plots, and Docker support for reproducible workflows.

## Project Overview

FASTQ → Gene Signature → Tumor vs Normal → Pathways → STRING (Docker-enabled)

This repository provides a complete end-to-end RNA-seq transcriptomics workflow combining:

Python-based RNA-seq preprocessing

Gene expression normalization and gene signature extraction

R-based tumor vs normal differential analysis

Functional enrichment (GO, KEGG, Reactome)

STRING protein–protein interaction (PPI) network analysis

Dockerized execution for reproducibility

Designed for PhD-level bioinformatics research, cancer genomics, and biomarker discovery.

**🚀 Pipeline Overview**

🔹 Part A — RNA-seq Processing (Python)
FASTQ → QC → Trimming → Alignment → Quantification → TPM → Gene Signature

🔹 Part B — Differential Expression & Enrichment (R)
Tumor vs Normal → log2FC → Volcano → GO / KEGG / Reactome → STRING

📂 Repository Structure
project/
│
├── Dockerfile
├── pipeline.py                # Python RNA-seq pipeline
├── deseq2_analysis.R          # Tumor vs Normal analysis
├── string_analysis.R          # STRING PPI analysis
├── README.md
│
├── data/
│   ├── SRR8261578_1.fastq
│   ├── SRR8261578_2.fastq
│   └── GRCh38_genome.fna
│
├── hisat2_index/
├── featurecounts_output/
├── normalization_output/
├── signature_output/
│
└── Outputs/
    ├── differentially_expressed_genes.csv
    ├── volcano_plot_log2FC_only.png
    ├── GO_enrichment_results.csv
    ├── KEGG_enrichment_results.csv
    ├── Reactome_enrichment_results.csv
    └── STRING_network_top50.png

**🧪 Part A — Python RNA-seq Pipeline**

✔ Features

FastQC (raw & trimmed reads)

Trimmomatic paired-end trimming

HISAT2 alignment (GRCh38)

Automatic GTF chromosome renaming (RefSeq compatible)

featureCounts gene quantification

TPM normalization

Top-gene signature extraction

Checkpoint-based execution (skips completed steps)

Automatic cleanup of temporary files

▶ Run with Docker (Recommended)
Build Docker image
docker build -t rnaseq-pipeline .

Run pipeline
docker run --rm \
  -v $(pwd)/data:/workdir/data \
  -v $(pwd)/hisat2_index:/workdir/hisat2_index \
  -v $(pwd)/featurecounts_output:/workdir/featurecounts_output \
  -v $(pwd)/normalization_output:/workdir/normalization_output \
  -v $(pwd)/signature_output:/workdir/signature_output \
  rnaseq-pipeline


📌 Main Outputs

normalized_counts.csv (TPM-normalized expression)

gene_signature.txt (top expressed genes)

🧬 Gene Signature Output
signature_output/gene_signature.txt


Logic

Genes ranked by TPM

Top 100 genes extracted

One gene per line

Example:

TP53
EGFR
MYC
CDK1
...

**📊 Part B — Tumor vs Normal Analysis (R)**
⚠ Design Note

This analysis is suitable for single tumor vs single normal comparisons:

No replicate-based dispersion estimation

log2 fold-change driven analysis

Intended for exploratory and biomarker ranking, not statistical inference

✔ Analysis Steps

Count matrix loading

Normalization

log2FC calculation

Volcano plot (log2FC-only)

Gene annotation via biomaRt (robust mirror handling)

GO, KEGG, and Reactome enrichment

High-resolution plots (publication-ready)

▶ Run R Analysis
source("deseq2_analysis.R")


📌 Outputs

Outputs/
├── differentially_expressed_genes.csv
├── volcano_plot_log2FC_only.png
├── GO_enrichment_results.csv
├── KEGG_enrichment_results.csv
└── Reactome_enrichment_results.csv

🧠 Functional Enrichment

Gene Ontology (BP / CC / MF)

KEGG pathways

Reactome pathways

Dot plots and ranked result tables

Used for biological interpretation and pathway prioritization.

**🧩 STRING PPI Network Analysis**
✔ STRING Workflow

Maps DE genes to STRING protein IDs

Retrieves interaction network

Filters top interacting genes

Generates publication-quality network plot

▶ Run STRING Analysis
source("string_analysis.R")


📌 Outputs

Outputs/
├── STRING_mapped_genes.csv
├── STRING_interactions.csv
└── STRING_network_top50.png

🐳 Docker Scope

| Component                 | Docker        |
| ------------------------- | ------------- |
| RNA-seq preprocessing     | ✅ Yes         |
| Normalization & signature | ✅ Yes         |
| Differential analysis (R) | ❌ Run locally |
| Enrichment & STRING       | ❌ Run locally |

R scripts are intentionally kept outside Docker to avoid Bioconductor mirror and Java dependency issues.

**🚀 Future Extensions**

Multi-replicate DESeq2 analysis
Automated report generation (HTML / PDF)
Single-cell RNA-seq integration
Nextflow / Snakemake conversion
Full Dockerization of R workflows
