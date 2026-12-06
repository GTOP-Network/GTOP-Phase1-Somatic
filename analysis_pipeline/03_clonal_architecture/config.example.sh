#!/usr/bin/env bash
# Configuration for stage 03 (clonal architecture)
# Copy to config.sh and edit. config.sh is git-ignored.

set -euo pipefail

# ---- paths ----
PROJECT_ROOT="${PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
REF_FASTA="${REF_FASTA:-/path/to/reference/genome.fa}"
CALLABLE_BED="${CALLABLE_BED:-/path/to/reference/callable_regions.bed}"
SAMPLE_SHEET="${SAMPLE_SHEET:-${PROJECT_ROOT}/analysis_pipeline/00_data_preparation/samples.tsv}"

# ---- compute ----
THREADS="${THREADS:-8}"
MEM_GB="${MEM_GB:-32}"
QUEUE="${QUEUE:-batch}"

# ---- output ----
OUTDIR="${OUTDIR:-${PROJECT_ROOT}/output}"
LOG_DIR="${LOG_DIR:-${PROJECT_ROOT}/logs}"
# ---- stage inputs ----
FILTERED_VCF="${FILTERED_VCF:-${OUTDIR}/02_filtering_annotation/cohort.somatic.filtered.vcf.gz}"
PURITY_TABLE="${PURITY_TABLE:-/path/to/purity/sample_purity.tsv}"
COPY_NUMBER_DIR="${COPY_NUMBER_DIR:-/path/to/copy_number}"

# ---- model settings ----
MIN_VAF="${MIN_VAF:-0.01}"
MAX_CLONES="${MAX_CLONES:-5}"

# ---- stage output ----
WORKDIR="${OUTDIR}/03_clonal_architecture"
