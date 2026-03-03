# rnaseq-nextflow-docker

A lightweight, reproducible **bulk RNA-seq analysis pipeline** implemented using **Nextflow + Docker**.  
The pipeline is portable across environments and has been validated on both **local WSL2 Ubuntu** and **cloud-based Linux virtual machines**.

---

## Overview

This project implements an end-to-end RNA-seq workflow with the following steps:

- **Quality Control**: FastQC and MultiQC  
- **Quantification**: Salmon (lightweight, alignment-free)  
- **Differential Expression Analysis**: DESeq2 using tximport  
- **Reproducibility**: Fully containerized execution with version capture  

The pipeline is designed to be:
- Portable and reproducible  
- Runnable within **8 GB RAM**  
- Suitable for both local development and cloud execution  

---

## Pipeline Steps

1. FASTQ quality control using FastQC  
2. Aggregated QC reporting using MultiQC  
3. Transcript-level quantification using Salmon  
4. Differential expression analysis using DESeq2  
5. Tool and environment version capture for reproducibility  

---

## Repository Structure

```
rnaseq-nextflow-docker/
├─ main.nf
├─ nextflow.config
├─ conf/
│  ├─ base.config
│  ├─ docker.config
│  └─ test.config
├─ docker/
│  ├─ Dockerfile
│  └─ environment.yml
├─ scripts/
│  ├─ run_deseq2.R
│  ├─ write_versions.sh
│  └─ helpers.sh
├─ assets/
│  ├─ samplesheet_example.csv
│  └─ demo_download.sh
├─ data/
│  ├─ fastq/
│  └─ ref/
└─ results/   (generated at runtime)
```

---

## Requirements

- Docker  
- Java (JDK ≥ 11)  
- Nextflow  

---

## Install Nextflow (One-Time)

```bash
curl -s https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/
```

Verify installation:

```bash
nextflow -version
docker --version
```

---

## Build the Docker Image

```bash
docker build -t rnaseq-nextflow:1.0 -f docker/Dockerfile docker/
```

---

## How to Run the Pipeline

### 1. Prepare FASTQ Files

Place FASTQ files in:

```
data/fastq/
```

---

### 2. Prepare Sample Sheet

Edit `assets/samplesheet_example.csv`:

```csv
sample,condition,fastq_1,fastq_2
S1,control,data/fastq/S1_R1.fastq.gz,data/fastq/S1_R2.fastq.gz
S2,control,data/fastq/S2_R1.fastq.gz,data/fastq/S2_R2.fastq.gz
```

---

### 3. Run Using Existing Salmon Index

```bash
nextflow run main.nf -profile docker \
  --samples assets/samplesheet_example.csv \
  --salmon_index /absolute/path/to/salmon_index \
  --outdir results
```

---

## Outputs

```
results/
├─ qc/
├─ quant/
├─ deseq2/
└─ versions/
```

---

## License

MIT License
