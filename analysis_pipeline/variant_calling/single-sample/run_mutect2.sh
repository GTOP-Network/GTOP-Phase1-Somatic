#!/bin/bash
set -euo pipefail

TUMOR_BAM="/path/to/tumor.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
PON_VCF="/path/to/pon.vcf.gz"
GERMLINE_RESOURCE="/path/to/af-only-gnomad.hg38.vcf.gz"
GATK_BIN="/path/to/gatk"

SAMPLE_NAME=$(basename "${TUMOR_BAM}" .bam)
mkdir -p "${OUTPUT_DIR}"

${GATK_BIN} Mutect2 \
    -R "${REF_FASTA}" \
    -I "${TUMOR_BAM}" \
    --panel-of-normals "${PON_VCF}" \
    --germline-resource "${GERMLINE_RESOURCE}" \
    -O "${OUTPUT_DIR}/${SAMPLE_NAME}.vcf.gz"

${GATK_BIN} FilterMutectCalls \
    -R "${REF_FASTA}" \
    -V "${OUTPUT_DIR}/${SAMPLE_NAME}.vcf.gz" \
    -O "${OUTPUT_DIR}/${SAMPLE_NAME}.filtered.vcf.gz"
