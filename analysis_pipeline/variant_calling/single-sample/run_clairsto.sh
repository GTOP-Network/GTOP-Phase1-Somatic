#!/bin/bash
set -euo pipefail

TUMOR_BAM="/path/to/tumor.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
CLAIRS_TO="/path/to/ClairS-TO/run_clairs_to"

SAMPLE_NAME=$(basename "${TUMOR_BAM}" .bam)
PLATFORM="ilmn"
THREADS=16

mkdir -p "${OUTPUT_DIR}"

source $(conda info --base)/etc/profile.d/conda.sh
conda activate clairs-to

${CLAIRS_TO} \
    --bam_fn="${TUMOR_BAM}" \
    --ref_fn="${REF_FASTA}" \
    --output_dir="${OUTPUT_DIR}" \
    --threads="${THREADS}" \
    --platform="${PLATFORM}" \
    --sample_name="${SAMPLE_NAME}"
