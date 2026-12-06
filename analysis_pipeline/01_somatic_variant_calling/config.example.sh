#!/usr/bin/env bash
# Configuration for stage 01 (somatic variant calling)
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
PAIRS="${PAIRS:-${PROJECT_ROOT}/analysis_pipeline/00_data_preparation/pairs.tsv}"
PANEL_OF_NORMALS="${PANEL_OF_NORMALS:-/path/to/resources/pon.vcf.gz}"
REPEAT_MASK="${REPEAT_MASK:-/path/to/resources/repeats.bed}"

# ---- caller settings ----
LRS_CALLER="${LRS_CALLER:-clairs}"
SRS_CALLER="${SRS_CALLER:-mutect2}"
MIN_ALT_READS="${MIN_ALT_READS:-3}"
MIN_BASE_QUALITY="${MIN_BASE_QUALITY:-20}"

# ---- stage output ----
WORKDIR="${OUTDIR}/01_somatic_variant_calling"
