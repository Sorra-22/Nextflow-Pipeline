# rnaseq-nextflow-docker

A lightweight, reproducible **bulk RNA-seq analysis pipeline** implemented using **Nextflow + Docker**.
The pipeline is portable across environments and has been validated on both **local WSL2 Ubuntu** and **cloud-based Linux virtual machines**.

---

## Overview

This project implements an end-to-end RNA-seq workflow with the following steps:

- **Quality Control**: FastQC and MultiQC
- **Quantification**: Salmon (lightweight, alignment-free)
- **Differential Expression Analysis**: DESeq2 using tximport
- **Reproducibility**: Fully containerised execution with version capture

The pipeline is designed to be:
- Portable and reproducible
- Runnable within **8 GB RAM**
- Suitable for both local development and cloud execution

---

## Pipeline Steps

| Step | Tool | Description |
|------|------|-------------|
| 1 | FastQC | Per-sample FASTQ quality assessment |
| 2 | MultiQC | Aggregated QC report across all samples |
| 3 | Salmon | Quasi-mapping transcript-level quantification |
| 4 | DESeq2 + tximport | Differential expression analysis |
| 5 | Version capture | Tool versions saved for reproducibility |

---

## Repository Structure

```
rnaseq-nextflow-docker/
├─ main.nf                     # Main Nextflow workflow (DSL2)
├─ nextflow.config             # Top-level configuration
├─ conf/
│  ├─ base.config              # Resource labels (low / medium / high)
│  ├─ docker.config            # Docker profile settings
│  └─ test.config              # Minimal test profile
├─ docker/
│  ├─ Dockerfile               # Single-image build (FastQC + Salmon + DESeq2)
│  └─ environment.yml          # Conda environment spec
├─ scripts/
│  ├─ run_deseq2.R             # DESeq2 analysis (tximport → DE → plots)
│  ├─ write_versions.sh        # Standalone version capture script
│  └─ helpers.sh               # Samplesheet validation helper
├─ assets/
│  ├─ samplesheet_example.csv  # Example samplesheet (edit to your data)
│  ├─ demo_download.sh         # Download public test data via SRA Toolkit
│  └─ NO_FILE                  # Sentinel for optional GTF input
├─ data/
│  ├─ fastq/                   # Place FASTQ files here
│  └─ ref/                     # Place reference files here (optional)
└─ results/                    # Generated at runtime
```

---

## Requirements

| Tool | Version |
|------|---------|
| Docker | ≥ 20.10 |
| Java (JDK) | ≥ 11 |
| Nextflow | ≥ 23.04 |

---

## Install Nextflow (One-Time)

```bash
curl -s https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/
```

Verify:

```bash
nextflow -version
docker --version
```

---

## Build the Docker Image

The Docker image bundles **FastQC**, **MultiQC**, **Salmon**, **R**, **DESeq2**, **tximport**, and plotting packages in a single Conda environment.

```bash
docker build -t rnaseq-nextflow:1.0 -f docker/Dockerfile docker/
```

---

## How to Run the Pipeline

### 1. Prepare FASTQ Files

Place FASTQ files in `data/fastq/` or use the demo downloader:

```bash
# Requires SRA Toolkit (fasterq-dump or fastq-dump)
bash assets/demo_download.sh
```

---

### 2. Prepare the Samplesheet

Edit `assets/samplesheet_example.csv`:

```csv
sample,condition,fastq_1,fastq_2
ctrl_1,control,data/fastq/ctrl_1_R1.fastq.gz,data/fastq/ctrl_1_R2.fastq.gz
ctrl_2,control,data/fastq/ctrl_2_R1.fastq.gz,data/fastq/ctrl_2_R2.fastq.gz
ctrl_3,control,data/fastq/ctrl_3_R1.fastq.gz,data/fastq/ctrl_3_R2.fastq.gz
trt_1,treatment,data/fastq/trt_1_R1.fastq.gz,data/fastq/trt_1_R2.fastq.gz
trt_2,treatment,data/fastq/trt_2_R1.fastq.gz,data/fastq/trt_2_R2.fastq.gz
trt_3,treatment,data/fastq/trt_3_R1.fastq.gz,data/fastq/trt_3_R2.fastq.gz
```

- Leave `fastq_2` empty for **single-end** samples.
- Minimum **3 biological replicates per condition** recommended for DESeq2.

---

### 3a. Run With a Pre-Built Salmon Index

```bash
nextflow run main.nf -profile docker \
  --samples    assets/samplesheet_example.csv \
  --salmon_index /absolute/path/to/salmon_index \
  --outdir     results
```

---

### 3b. Run With Auto-Download + Index Build

```bash
nextflow run main.nf -profile docker \
  --samples        assets/samplesheet_example.csv \
  --transcript_url 'https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz' \
  --outdir         results
```

---

### 3c. Enable Gene-Level DE (requires a GTF)

```bash
nextflow run main.nf -profile docker \
  --samples      assets/samplesheet_example.csv \
  --salmon_index /absolute/path/to/salmon_index \
  --gtf          /absolute/path/to/Homo_sapiens.GRCh38.110.gtf \
  --outdir       results
```

Without `--gtf`, DESeq2 runs at the **transcript level** (`txOut = TRUE`).

---

### 3d. Quick Validation (test profile)

```bash
nextflow run main.nf -profile docker,test
```

Runs FastQC + Salmon only; DESeq2 is skipped. Downloads the full human cDNA FASTA automatically.

---

## Key Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--samples` | `assets/samplesheet_example.csv` | Samplesheet CSV |
| `--outdir` | `results` | Output directory |
| `--threads` | `4` | CPUs per process |
| `--salmon_index` | `null` | Path to existing Salmon index |
| `--transcript_fasta` | `null` | Local transcript FASTA (`.fa` or `.fa.gz`) |
| `--transcript_url` | `null` | Remote transcript FASTA URL |
| `--gtf` | `null` | GTF annotation for gene-level DE |
| `--skip_qc` | `false` | Skip FastQC / MultiQC |
| `--skip_deseq2` | `false` | Skip DESeq2 |

---

## Outputs

```
results/
├─ qc/
│  ├─ fastqc/<sample>/       # Per-sample FastQC ZIP + HTML
│  └─ multiqc/               # multiqc_report.html
├─ ref/
│  ├─ transcripts.fa.gz      # Downloaded/copied transcript FASTA
│  └─ salmon_index/          # Built Salmon index
├─ quant/
│  └─ <sample>/              # Salmon quant.sf + aux files per sample
├─ deseq2/
│  ├─ deseq2_results.csv     # DE results (all contrasts vs reference)
│  ├─ normalized_counts.csv  # DESeq2 size-factor-normalised counts
│  ├─ pca.png                # PCA plot (VST-transformed data)
│  ├─ volcano.png            # Volcano plot (first contrast)
│  └─ sessionInfo.txt        # R session info
└─ versions/
   └─ tool_versions.txt      # Versions of all tools used
```

---

## Samplesheet Validation

Validate your samplesheet before running the pipeline:

```bash
bash scripts/helpers.sh assets/samplesheet_example.csv
```

---

## License

MIT License
