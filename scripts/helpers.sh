#!/usr/bin/env bash
# =============================================================================
# helpers.sh
# Standalone samplesheet validation helper.
# Usage:  bash scripts/helpers.sh assets/samplesheet_example.csv
# Exit 0 = valid; Exit 1 = errors found.
# =============================================================================
set -euo pipefail

SAMPLESHEET="${1:-}"

if [[ -z "${SAMPLESHEET}" ]]; then
    echo "Usage: $0 <samplesheet.csv>" >&2
    exit 1
fi

if [[ ! -f "${SAMPLESHEET}" ]]; then
    echo "ERROR: samplesheet not found: ${SAMPLESHEET}" >&2
    exit 1
fi

ERRORS=0

# Check header
HEADER=$(head -1 "${SAMPLESHEET}")
for COL in sample condition fastq_1; do
    if ! echo "${HEADER}" | grep -qw "${COL}"; then
        echo "ERROR: missing required column '${COL}' in header: ${HEADER}" >&2
        ERRORS=$((ERRORS + 1))
    fi
done

[[ "${ERRORS}" -gt 0 ]] && exit 1

# Check each data row
ROW_NUM=1
while IFS=',' read -r sample condition fastq_1 fastq_2 _rest; do
    ROW_NUM=$((ROW_NUM + 1))
    # Skip header row
    [[ "${sample}" == "sample" ]] && continue
    # Trim whitespace
    sample="${sample// /}"
    condition="${condition// /}"
    fastq_1="${fastq_1// /}"
    fastq_2="${fastq_2// /}"

    if [[ -z "${sample}" || -z "${condition}" || -z "${fastq_1}" ]]; then
        echo "ERROR: row ${ROW_NUM}: sample/condition/fastq_1 must not be empty" >&2
        ERRORS=$((ERRORS + 1))
        continue
    fi

    if [[ ! -f "${fastq_1}" ]]; then
        echo "WARNING: row ${ROW_NUM}: fastq_1 not found: ${fastq_1}" >&2
    fi

    if [[ -n "${fastq_2}" && ! -f "${fastq_2}" ]]; then
        echo "WARNING: row ${ROW_NUM}: fastq_2 not found: ${fastq_2}" >&2
    fi
done < "${SAMPLESHEET}"

if [[ "${ERRORS}" -gt 0 ]]; then
    echo "Samplesheet validation FAILED with ${ERRORS} error(s)." >&2
    exit 1
fi

echo "Samplesheet OK: ${SAMPLESHEET}"
