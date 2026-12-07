#!/bin/bash
set -euo pipefail

TUMOR_BAM="/path/to/tumor.bam"
NORMAL_BAM="/path/to/normal.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
PON_VCF="/path/to/pon.vcf.gz"
GERMLINE_RESOURCE="/path/to/af-only-gnomad.hg38.vcf.gz"
GATK_BIN="/path/to/gatk"

TUMOR_NAME=$(basename "${TUMOR_BAM}" .bam)
NORMAL_NAME=$(basename "${NORMAL_BAM}" .bam)

mkdir -p "${OUTPUT_DIR}"

${GATK_BIN} Mutect2 \
    -R "${REF_FASTA}" \
    -I "${TUMOR_BAM}" \
    -I "${NORMAL_BAM}" \
    -normal "${NORMAL_NAME}" \
    --germline-resource "${GERMLINE_RESOURCE}" \
    --panel-of-normals "${PON_VCF}" \
    -O "${OUTPUT_DIR}/${TUMOR_NAME}.vcf.gz"

${GATK_BIN} FilterMutectCalls \
    -R "${REF_FASTA}" \
    -V "${OUTPUT_DIR}/${TUMOR_NAME}.vcf.gz" \
    -O "${OUTPUT_DIR}/${TUMOR_NAME}.filtered.vcf.gz"
