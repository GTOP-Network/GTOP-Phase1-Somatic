#!/bin/bash
set -euo pipefail

TUMOR_BAM="/path/to/tumor.bam"
NORMAL_BAM="/path/to/normal.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
SIF_PATH="/path/to/deepsomatic.sif"

TUMOR_NAME=$(basename "${TUMOR_BAM}" .bam)
NORMAL_NAME=$(basename "${NORMAL_BAM}" .bam)
NUM_SHARDS=28

mkdir -p "${OUTPUT_DIR}"

singularity exec \
    -B /path/to/data:/data \
    "${SIF_PATH}" \
    run_deepsomatic \
    --model_type=WGS \
    --ref="${REF_FASTA}" \
    --reads_tumor="${TUMOR_BAM}" \
    --reads_normal="${NORMAL_BAM}" \
    --output_vcf="${OUTPUT_DIR}/${TUMOR_NAME}.vcf.gz" \
    --output_gvcf="${OUTPUT_DIR}/${TUMOR_NAME}.g.vcf.gz" \
    --sample_name_tumor="${TUMOR_NAME}" \
    --sample_name_normal="${NORMAL_NAME}" \
    --num_shards="${NUM_SHARDS}" \
    --intermediate_results_dir="${OUTPUT_DIR}/tmp" \
    --use_default_pon_filtering=false
