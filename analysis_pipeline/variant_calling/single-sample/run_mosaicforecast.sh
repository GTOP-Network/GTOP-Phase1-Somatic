#!/bin/bash
set -euo pipefail

INPUT_VCF="/path/to/input.vcf.gz"
TUMOR_BAM="/path/to/tumor.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
UMAP_BW="/path/to/k24.umap.wg.bw"
MF_DIR="/path/to/MosaicForecast"

SAMPLE_NAME=$(basename "${INPUT_VCF}" .vcf.gz)

mkdir -p "${OUTPUT_DIR}"
cd "${OUTPUT_DIR}"

source $(conda info --base)/etc/profile.d/conda.sh
conda activate mosaicforecast

zcat "${INPUT_VCF}" | awk 'BEGIN{OFS="\t"} !/^#/ && $10 ~ /0\/1/ {
    split($10,a,":");
    if(a[3]>=0.01 && a[3]<=0.4)
        print $1,$2-1,$2,$4,$5,"'${SAMPLE_NAME}'",a[3]
}' > candidates.bed

python ${MF_DIR}/ReadLevel_Features_extraction.py \
    candidates.bed \
    features.txt \
    $(dirname "${TUMOR_BAM}") \
    "${REF_FASTA}" \
    "${UMAP_BW}" \
    8 bam

Rscript ${MF_DIR}/Prediction.R \
    features.txt \
    ${MF_DIR}/models_trained/250xRFmodel_addRMSK_Refine.rds \
    Refine \
    ${SAMPLE_NAME}.predictions
