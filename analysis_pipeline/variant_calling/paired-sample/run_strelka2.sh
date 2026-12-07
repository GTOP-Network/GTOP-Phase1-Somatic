#!/bin/bash
set -euo pipefail

TUMOR_BAM="/path/to/tumor.bam"
NORMAL_BAM="/path/to/normal.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
STRELKA_BIN="/path/to/strelka/bin/configureStrelkaSomaticWorkflow.py"

TUMOR_NAME=$(basename "${TUMOR_BAM}" .bam)
THREADS=28

ANALYSIS_DIR="${OUTPUT_DIR}/strelka_analysis"
mkdir -p "${OUTPUT_DIR}"

source $(conda info --base)/etc/profile.d/conda.sh
conda activate python2.7

python "${STRELKA_BIN}" \
    --normalBam="${NORMAL_BAM}" \
    --tumorBam="${TUMOR_BAM}" \
    --referenceFasta="${REF_FASTA}" \
    --runDir="${ANALYSIS_DIR}"

python "${ANALYSIS_DIR}/runWorkflow.py" -m local -j "${THREADS}"

conda activate python3
bcftools concat \
    --allow-overlaps \
    --rm-dups all \
    -O z \
    -o "${OUTPUT_DIR}/${TUMOR_NAME}.vcf.gz" \
    "${ANALYSIS_DIR}/results/variants/somatic.snvs.vcf.gz" \
    "${ANALYSIS_DIR}/results/variants/somatic.indels.vcf.gz"

bcftools index --tbi "${OUTPUT_DIR}/${TUMOR_NAME}.vcf.gz"
