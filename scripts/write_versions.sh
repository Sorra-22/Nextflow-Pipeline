#!/usr/bin/env bash
# =============================================================================
# write_versions.sh
# Capture versions of all pipeline tools to tool_versions.txt.
# Called standalone or sourced from the VERSIONS_CAPTURE Nextflow process.
# =============================================================================
set -euo pipefail

OUT="${1:-tool_versions.txt}"

{
    echo "=== RNA-seq Pipeline — Tool Versions ==="
    echo "Date    : $(date -u '+%Y-%m-%d %H:%M:%S UTC')"
    echo ""

    echo "--- Quality Control ---"
    fastqc --version 2>&1 | head -1  || echo "FastQC   : not found"
    multiqc --version 2>&1 | head -1 || echo "MultiQC  : not found"

    echo ""
    echo "--- Quantification ---"
    salmon --version 2>&1 | grep -i "salmon" | head -1 || echo "Salmon   : not found"

    echo ""
    echo "--- Differential Expression ---"
    Rscript -e 'cat("R          :", R.version$major, ".", R.version$minor, "\n", sep="")' \
        || echo "R          : not found"
    Rscript -e 'cat("DESeq2     :", as.character(packageVersion("DESeq2")), "\n")' \
        || echo "DESeq2     : not found"
    Rscript -e 'cat("tximport   :", as.character(packageVersion("tximport")), "\n")' \
        || echo "tximport   : not found"
    Rscript -e 'cat("ggplot2    :", as.character(packageVersion("ggplot2")), "\n")' \
        || echo "ggplot2    : not found"

    echo ""
    echo "--- System ---"
    uname -srm || true
    python --version 2>&1 || echo "Python : not found"

} > "${OUT}"

echo "[versions] Written to ${OUT}"
