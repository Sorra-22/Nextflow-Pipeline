#!/usr/bin/env bash
# =============================================================================
# demo_download.sh
# Downloads a small publicly-available RNA-seq dataset from ENA for demo/testing.
#
# Dataset: Human PBMC paired-end 2×75 bp (SRP073813, 6 samples: 3 control + 3 treated)
# Each FASTQ is sub-sampled to 500 000 reads to keep download sizes small.
#
# Requirements: curl, fastq-dump or fasterq-dump (SRA Toolkit)
#
# Usage:
#   bash assets/demo_download.sh
#   # FASTQs are saved to data/fastq/
#   # Update assets/samplesheet_example.csv if you change sample names.
# =============================================================================
set -euo pipefail

OUTDIR="data/fastq"
mkdir -p "${OUTDIR}"

# ─── Accessions ───────────────────────────────────────────────────────────────
# Replace these with any small paired-end accessions of your choice.
declare -A SAMPLES=(
    ["ctrl_1"]="SRR3396381"
    ["ctrl_2"]="SRR3396382"
    ["ctrl_3"]="SRR3396383"
    ["trt_1"]="SRR3396384"
    ["trt_2"]="SRR3396385"
    ["trt_3"]="SRR3396386"
)

N_READS=500000   # reads to keep (sub-sample for speed)

# ─── Check tools ──────────────────────────────────────────────────────────────
if command -v fasterq-dump &>/dev/null; then
    DL_TOOL="fasterq-dump"
elif command -v fastq-dump &>/dev/null; then
    DL_TOOL="fastq-dump"
else
    echo "ERROR: fasterq-dump or fastq-dump (SRA Toolkit) not found." >&2
    echo "Install from: https://github.com/ncbi/sra-tools/wiki/02.-Installing-SRA-Toolkit" >&2
    exit 1
fi

echo "Using download tool: ${DL_TOOL}"

# ─── Download ─────────────────────────────────────────────────────────────────
for SAMPLE in "${!SAMPLES[@]}"; do
    SRR="${SAMPLES[$SAMPLE]}"
    R1="${OUTDIR}/${SAMPLE}_R1.fastq.gz"
    R2="${OUTDIR}/${SAMPLE}_R2.fastq.gz"

    if [[ -f "${R1}" && -f "${R2}" ]]; then
        echo "[skip] ${SAMPLE} already downloaded"
        continue
    fi

    echo "[download] ${SAMPLE} (${SRR})"

    if [[ "${DL_TOOL}" == "fasterq-dump" ]]; then
        fasterq-dump "${SRR}" \
            --outdir "${OUTDIR}" \
            --split-files \
            --threads 4 \
            --progress

        # Rename to match samplesheet naming convention
        mv "${OUTDIR}/${SRR}_1.fastq" "${OUTDIR}/${SAMPLE}_R1.fastq" 2>/dev/null || true
        mv "${OUTDIR}/${SRR}_2.fastq" "${OUTDIR}/${SAMPLE}_R2.fastq" 2>/dev/null || true

        # Sub-sample and compress
        head -n $((N_READS * 4)) "${OUTDIR}/${SAMPLE}_R1.fastq" | gzip > "${R1}"
        head -n $((N_READS * 4)) "${OUTDIR}/${SAMPLE}_R2.fastq" | gzip > "${R2}"
        rm -f "${OUTDIR}/${SAMPLE}_R1.fastq" "${OUTDIR}/${SAMPLE}_R2.fastq"

    else
        # fastq-dump (slower but universally available)
        fastq-dump "${SRR}" \
            --outdir "${OUTDIR}" \
            --split-files \
            --gzip \
            --readids \
            -X "${N_READS}"

        mv "${OUTDIR}/${SRR}_1.fastq.gz" "${R1}" 2>/dev/null || true
        mv "${OUTDIR}/${SRR}_2.fastq.gz" "${R2}" 2>/dev/null || true
    fi

    echo "[done] ${SAMPLE}: ${R1}  ${R2}"
done

echo ""
echo "All downloads complete. FASTQ files are in: ${OUTDIR}/"
echo "Run the pipeline with:"
echo "  nextflow run main.nf -profile docker \\"
echo "    --samples assets/samplesheet_example.csv \\"
echo "    --transcript_url 'https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz' \\"
echo "    --outdir results"
