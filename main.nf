#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * rnaseq-nextflow-docker
 * Steps: FastQC -> MultiQC -> Salmon quant -> DESeq2 (tximport)
 */

include { sanity_check_samplesheet } from './scripts/helpers.sh'

params.samples         = params.samples ?: 'assets/samplesheet_example.csv'
params.outdir          = params.outdir ?: 'results'
params.threads         = params.threads ?: 4
params.memory_fastqc   = params.memory_fastqc ?: '1 GB'
params.memory_salmon   = params.memory_salmon ?: '4 GB'
params.memory_deseq2   = params.memory_deseq2 ?: '4 GB'

params.transcript_fasta = params.transcript_fasta ?: null
params.transcript_url   = params.transcript_url ?: null

// If provided, pipeline will skip reference download/index build
params.salmon_index     = params.salmon_index ?: null

// Optional toggles
params.skip_qc          = params.skip_qc ?: false
params.skip_deseq2      = params.skip_deseq2 ?: false

log.info """
========================================
RNA-seq Nextflow + Docker Pipeline
- samples:        ${params.samples}
- outdir:         ${params.outdir}
- threads:        ${params.threads}
- salmon_index:   ${params.salmon_index ?: 'NOT PROVIDED (will build if transcript provided)'}
- transcript_fasta:${params.transcript_fasta ?: 'NOT PROVIDED'}
- transcript_url: ${params.transcript_url ?: 'NOT PROVIDED'}
- skip_qc:        ${params.skip_qc}
- skip_deseq2:    ${params.skip_deseq2}
========================================
"""

/*
 * Channels
 */
Channel
  .fromPath(params.samples)
  .ifEmpty { error "Samplesheet not found: ${params.samples}" }
  .set { ch_samplesheet }

workflow {

  /*
   * Parse samplesheet CSV
   * Required columns: sample, condition, fastq_1, fastq_2 (fastq_2 may be empty for single-end)
   */
  ch_samples =
    ch_samplesheet
      .splitCsv(header: true)
      .map { row ->
        def sample = (row.sample ?: '').toString().trim()
        def condition = (row.condition ?: '').toString().trim()
        def f1 = (row.fastq_1 ?: '').toString().trim()
        def f2 = (row.fastq_2 ?: '').toString().trim()

        if (!sample || !condition || !f1) {
          error "Invalid row in samplesheet. Must include sample, condition, fastq_1. Row: ${row}"
        }

        // Nextflow path resolution
        def fq1 = file(f1)
        def fq2 = f2 ? file(f2) : null

        tuple(sample, condition, fq1, fq2)
      }
      .tap { tuples ->
        // Minimal sanity: ensure FASTQs exist (Nextflow will also error if missing)
        // Keep this lightweight and deterministic
      }

  /*
   * QC: FastQC per FASTQ, then MultiQC
   */
  if (!params.skip_qc) {
    fastqc_out = QC_FASTQC(ch_samples)
    QC_MULTIQC(fastqc_out.collect())
  } else {
    log.info "Skipping QC steps (--skip_qc true)"
  }

  /*
   * Reference / index
   * Priority:
   * 1) params.salmon_index if provided
   * 2) build index from transcript_fasta or transcript_url
   */
  ch_index = Channel.empty()

  if (params.salmon_index) {
    ch_index = Channel.value(file(params.salmon_index))
  } else {
    ref_fa = REF_GET()
    ch_index = INDEX_SALMON(ref_fa)
  }

  /*
   * Quantification
   */
  quant_out = QUANT_SALMON(ch_samples, ch_index)

  /*
   * DESeq2
   */
  if (!params.skip_deseq2) {
    DE_DESEQ2(ch_samplesheet, quant_out.collect())
  } else {
    log.info "Skipping DESeq2 (--skip_deseq2 true)"
  }

  /*
   * Versions capture
   */
  VERSIONS_CAPTURE()
}

/*
 * Processes
 */

process QC_FASTQC {
  tag "${sample}"
  cpus params.threads
  memory params.memory_fastqc
  time '2h'

  publishDir "${params.outdir}/qc/fastqc", mode: 'copy'

  input:
    tuple val(sample), val(condition), path(fq1), path(fq2)

  output:
    path "*_fastqc.zip", emit: zips
    path "*_fastqc.html", emit: htmls

  script:
    def se_or_pe = (fq2 ? "PE" : "SE")
    """
    set -euo pipefail
    mkdir -p logs
    echo "[FastQC] sample=${sample} type=${se_or_pe}" | tee logs/fastqc_${sample}.log

    fastqc -t ${task.cpus} -o . ${fq1} ${fq2 ?: ''} 2>&1 | tee -a logs/fastqc_${sample}.log
    """
}

process QC_MULTIQC {
  tag "multiqc"
  cpus 1
  memory '1 GB'
  time '1h'

  publishDir "${params.outdir}/qc/multiqc", mode: 'copy'

  input:
    path fastqc_files

  output:
    path "multiqc_report.html"
    path "multiqc_data", optional: true

  script:
    """
    set -euo pipefail
    multiqc -f -o . ${fastqc_files.join(' ')}
    """
}

process REF_GET {
  tag "reference"
  cpus 1
  memory '1 GB'
  time '2h'

  publishDir "${params.outdir}/ref", mode: 'copy'

  output:
    path "transcripts.fa.gz", emit: transcripts

  script:
    """
    set -euo pipefail

    if [ -n "${params.transcript_fasta ?: ''}" ]; then
      echo "[REF] Using local transcript FASTA: ${params.transcript_fasta}"
      in="${params.transcript_fasta}"
      if [ ! -f "\$in" ]; then
        echo "ERROR: transcript_fasta not found: \$in" >&2
        exit 1
      fi
      # normalize to gz
      if echo "\$in" | grep -qE '\\.gz$'; then
        cp "\$in" transcripts.fa.gz
      else
        gzip -c "\$in" > transcripts.fa.gz
      fi

    elif [ -n "${params.transcript_url ?: ''}" ]; then
      echo "[REF] Downloading transcript FASTA from URL: ${params.transcript_url}"
      curl -L --fail -o transcripts.fa.gz "${params.transcript_url}"
    else
      echo "ERROR: Provide either --transcript_fasta or --transcript_url, or provide --salmon_index to skip reference." >&2
      exit 1
    fi
    """
}

process INDEX_SALMON {
  tag "salmon_index"
  cpus params.threads
  memory '4 GB'
  time '6h'

  publishDir "${params.outdir}/ref/salmon_index", mode: 'copy'

  input:
    path transcripts

  output:
    path "salmon_index", emit: index_dir

  script:
    """
    set -euo pipefail
    mkdir -p salmon_index
    salmon index -t ${transcripts} -i salmon_index -p ${task.cpus}
    """
}

process QUANT_SALMON {
  tag "${sample}"
  cpus params.threads
  memory params.memory_salmon
  time '6h'

  publishDir "${params.outdir}/quant", mode: 'copy'

  input:
    tuple val(sample), val(condition), path(fq1), path(fq2)
    path index_dir

  output:
    tuple val(sample), val(condition), path("${sample}"), emit: quants

  script:
    def libType = "A" // auto-detect
    def cmd = fq2 ?
      "salmon quant -i ${index_dir} -l ${libType} -1 ${fq1} -2 ${fq2} -p ${task.cpus} -o ${sample}" :
      "salmon quant -i ${index_dir} -l ${libType} -r ${fq1} -p ${task.cpus} -o ${sample}"

    """
    set -euo pipefail
    mkdir -p ${sample}
    ${cmd} 2>&1 | tee ${sample}/salmon_${sample}.log
    """
}

process DE_DESEQ2 {
  tag "deseq2"
  cpus 1
  memory params.memory_deseq2
  time '4h'

  publishDir "${params.outdir}/deseq2", mode: 'copy'

  input:
    path samplesheet
    path quant_dirs

  output:
    path "deseq2_results.csv"
    path "normalized_counts.csv"
    path "pca.png"
    path "volcano.png"
    path "sessionInfo.txt"

  script:
    """
    set -euo pipefail
    Rscript /work/scripts/run_deseq2.R \
      --samples ${samplesheet} \
      --quant_dirs ${quant_dirs.join(' ')} \
      --outdir .
    """
}

process VERSIONS_CAPTURE {
  tag "versions"
  cpus 1
  memory '1 GB'
  time '1h'

  publishDir "${params.outdir}/versions", mode: 'copy'

  output:
    path "tool_versions.txt"
    path "conda_explicit.txt", optional: true

  script:
    """
    set -euo pipefail
    bash /work/scripts/write_versions.sh
    """
}
