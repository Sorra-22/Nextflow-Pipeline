#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * rnaseq-nextflow-docker
 * End-to-end bulk RNA-seq: FastQC → MultiQC → Salmon quant → DESeq2 (tximport)
 */

// ─── Parameters ──────────────────────────────────────────────────────────────
params.samples           = params.samples           ?: 'assets/samplesheet_example.csv'
params.outdir            = params.outdir            ?: 'results'
params.threads           = params.threads           ?: 4
params.memory_fastqc     = params.memory_fastqc     ?: '2 GB'
params.memory_salmon     = params.memory_salmon     ?: '8 GB'
params.memory_deseq2     = params.memory_deseq2     ?: '4 GB'

// Reference inputs (one of the three is required for quantification)
params.transcript_fasta  = params.transcript_fasta  ?: null
params.transcript_url    = params.transcript_url    ?: null
params.salmon_index      = params.salmon_index      ?: null

// Optional gene-level annotation for DESeq2 (enables gene-level DE; omit for transcript-level)
params.gtf               = params.gtf               ?: null

// Optional toggles
params.skip_qc           = params.skip_qc           ?: false
params.skip_deseq2       = params.skip_deseq2       ?: false

// ─── Banner ──────────────────────────────────────────────────────────────────
log.info """
========================================
  RNA-seq Nextflow + Docker Pipeline
========================================
  samples         : ${params.samples}
  outdir          : ${params.outdir}
  threads         : ${params.threads}
  salmon_index    : ${params.salmon_index    ?: '(will build from transcript)'}
  transcript_fasta: ${params.transcript_fasta ?: 'NOT PROVIDED'}
  transcript_url  : ${params.transcript_url   ?: 'NOT PROVIDED'}
  gtf             : ${params.gtf             ?: 'NOT PROVIDED (transcript-level DE)'}
  skip_qc         : ${params.skip_qc}
  skip_deseq2     : ${params.skip_deseq2}
========================================
"""

// ─── Workflow ────────────────────────────────────────────────────────────────
workflow {

    /*
     * Parse samplesheet CSV
     * Required columns: sample, condition, fastq_1
     * Optional column : fastq_2 (empty string → single-end mode)
     */
    ch_samples = Channel
        .fromPath(params.samples, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            def sample    = row.sample?.trim()
            def condition = row.condition?.trim()
            def f1        = row.fastq_1?.trim()
            def f2        = row.fastq_2?.trim() ?: ''

            if (!sample || !condition || !f1) {
                error "Invalid samplesheet row (needs: sample, condition, fastq_1). Row: ${row}"
            }

            def fq1 = file(f1, checkIfExists: true)
            def fq2 = f2 ? file(f2, checkIfExists: true) : []

            tuple(sample, condition, fq1, fq2)
        }

    // ── QC: FastQC per sample, MultiQC aggregate ──────────────────────────
    if (!params.skip_qc) {
        QC_FASTQC(ch_samples)
        QC_MULTIQC(QC_FASTQC.out.zips.collect())
    } else {
        log.info "Skipping QC steps (--skip_qc true)"
    }

    // ── Reference / Salmon index ──────────────────────────────────────────
    //  Priority: (1) existing index → (2) local FASTA → (3) remote URL
    if (params.salmon_index) {
        ch_index = Channel.value(file(params.salmon_index, checkIfExists: true))
    } else if (params.transcript_fasta || params.transcript_url) {
        REF_GET()
        INDEX_SALMON(REF_GET.out.transcripts)
        ch_index = INDEX_SALMON.out.index_dir.first()
    } else {
        error "Provide one of: --salmon_index, --transcript_fasta, or --transcript_url"
    }

    // ── Quantification: Salmon quasi-mapping ──────────────────────────────
    QUANT_SALMON(ch_samples, ch_index)

    // ── Differential expression: DESeq2 via tximport ─────────────────────
    if (!params.skip_deseq2) {

        // Collect quantification output directories
        ch_quant_dirs = QUANT_SALMON.out.quants
            .map { sample, condition, dir -> dir }
            .collect()

        // Stage GTF only if provided; otherwise use sentinel NO_FILE
        ch_gtf = params.gtf
            ? Channel.value(file(params.gtf, checkIfExists: true))
            : Channel.value(file("${projectDir}/assets/NO_FILE"))

        DE_DESEQ2(
            Channel.fromPath(params.samples, checkIfExists: true),
            ch_quant_dirs,
            ch_gtf,
            Channel.value(file("${projectDir}/scripts/run_deseq2.R", checkIfExists: true))
        )

    } else {
        log.info "Skipping DESeq2 (--skip_deseq2 true)"
    }

    // ── Tool & environment version capture ────────────────────────────────
    VERSIONS_CAPTURE()
}

// ─── Processes ───────────────────────────────────────────────────────────────

process QC_FASTQC {
    tag "${sample}"
    label 'process_low'

    publishDir "${params.outdir}/qc/fastqc/${sample}", mode: 'copy'

    input:
        tuple val(sample), val(condition), path(fq1), path(fq2)

    output:
        path "*_fastqc.zip",  emit: zips
        path "*_fastqc.html", emit: htmls

    script:
        def reads = fq2 ? "${fq1} ${fq2}" : "${fq1}"
        """
        fastqc -t ${task.cpus} -o . ${reads}
        """
}

process QC_MULTIQC {
    tag "multiqc"
    label 'process_low'

    publishDir "${params.outdir}/qc/multiqc", mode: 'copy'

    input:
        path fastqc_zips

    output:
        path "multiqc_report.html"
        path "multiqc_data", optional: true

    script:
        """
        multiqc -f -o . .
        """
}

process REF_GET {
    tag "reference"
    label 'process_low'

    publishDir "${params.outdir}/ref", mode: 'copy'

    output:
        path "transcripts.fa.gz", emit: transcripts

    script:
        if (params.transcript_fasta) {
            """
            set -euo pipefail
            in="${params.transcript_fasta}"
            [[ -f "\$in" ]] || { echo "ERROR: transcript_fasta not found: \$in" >&2; exit 1; }
            if echo "\$in" | grep -qE '\\.gz\$'; then
                cp "\$in" transcripts.fa.gz
            else
                gzip -c "\$in" > transcripts.fa.gz
            fi
            """
        } else {
            """
            curl -fsSL -o transcripts.fa.gz "${params.transcript_url}"
            """
        }
}

process INDEX_SALMON {
    tag "salmon_index"
    label 'process_high'

    publishDir "${params.outdir}/ref/salmon_index", mode: 'copy'

    input:
        path transcripts

    output:
        path "salmon_index", emit: index_dir

    script:
        """
        salmon index \
            -t ${transcripts} \
            -i salmon_index \
            -p ${task.cpus}
        """
}

process QUANT_SALMON {
    tag "${sample}"
    label 'process_medium'

    publishDir "${params.outdir}/quant", mode: 'copy'

    input:
        tuple val(sample), val(condition), path(fq1), path(fq2)
        path index_dir

    output:
        tuple val(sample), val(condition), path("${sample}"), emit: quants

    script:
        def reads = fq2 ? "-1 ${fq1} -2 ${fq2}" : "-r ${fq1}"
        """
        salmon quant \
            -i ${index_dir} \
            -l A \
            ${reads} \
            -p ${task.cpus} \
            --validateMappings \
            --gcBias \
            -o ${sample} \
            2>&1 | tee ${sample}_salmon.log
        """
}

process DE_DESEQ2 {
    tag "deseq2"
    label 'process_medium'

    publishDir "${params.outdir}/deseq2", mode: 'copy'

    input:
        path samplesheet
        path quant_dirs
        path gtf
        path rscript

    output:
        path "deseq2_results.csv",    emit: results
        path "normalized_counts.csv", emit: norm_counts
        path "pca.png",               emit: pca
        path "volcano.png",           emit: volcano
        path "sessionInfo.txt",       emit: session_info

    script:
        // Build comma-separated list of staged quant directory names
        def qd_names = (quant_dirs instanceof List)
            ? quant_dirs.collect { it.name }.join(',')
            : quant_dirs.name
        def gtf_arg = (gtf.name == 'NO_FILE') ? '' : "--gtf ${gtf}"
        """
        Rscript ${rscript} \
            --samples     ${samplesheet} \
            --quant_dirs  "${qd_names}" \
            ${gtf_arg} \
            --outdir      .
        """
}

process VERSIONS_CAPTURE {
    tag "versions"
    label 'process_low'

    publishDir "${params.outdir}/versions", mode: 'copy'

    output:
        path "tool_versions.txt"

    script:
        """
        {
            echo "=== Tool Versions ==="
            echo "Date       : \$(date -u '+%Y-%m-%d %H:%M:%S UTC')"
            echo "Nextflow   : ${workflow.nextflow.version}"
            echo ""
            fastqc --version 2>&1 | head -1        || echo "FastQC   : not found"
            multiqc --version 2>&1 | head -1       || echo "MultiQC  : not found"
            salmon --version 2>&1 | head -2 | tail -1 || echo "Salmon   : not found"
            Rscript -e 'cat("R          :", R.version\$major, ".", R.version\$minor, "\\n", sep="")' \
                || echo "R          : not found"
            Rscript -e 'cat("DESeq2     :", as.character(packageVersion("DESeq2")), "\\n")' \
                || echo "DESeq2     : not found"
            Rscript -e 'cat("tximport   :", as.character(packageVersion("tximport")), "\\n")' \
                || echo "tximport   : not found"
            Rscript -e 'cat("ggplot2    :", as.character(packageVersion("ggplot2")), "\\n")' \
                || echo "ggplot2    : not found"
        } > tool_versions.txt
        """
}
