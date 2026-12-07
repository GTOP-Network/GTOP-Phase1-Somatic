#!/bin/bash
set -euo pipefail

TUMOR_BAM="/path/to/tumor.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
SIF_PATH="/path/to/deepsomatic.sif"

SAMPLE_NAME=$(basename "${TUMOR_BAM}" .bam)
NUM_SHARDS=16

mkdir -p "${OUTPUT_DIR}"

singularity exec \
    -B /path/to/data:/data \
    "${SIF_PATH}" \
    run_deepsomatic \
    --model_type=WGS_TUMOR_ONLY \
    --ref="${REF_FASTA}" \
    --reads_tumor="${TUMOR_BAM}" \
    --output_vcf="${OUTPUT_DIR}/${SAMPLE_NAME}.vcf.gz" \
    --output_gvcf="${OUTPUT_DIR}/${SAMPLE_NAME}.g.vcf.gz" \
    --sample_name_tumor="${SAMPLE_NAME}" \
    --num_shards="${NUM_SHARDS}" \
    --intermediate_results_dir="${OUTPUT_DIR}/tmp" \
    --use_default_pon_filtering=false
