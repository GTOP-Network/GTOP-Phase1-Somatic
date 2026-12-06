#!/usr/bin/env bash
# Configuration for stage 00 (data preparation)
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
METADATA_EXPORT="${METADATA_EXPORT:-/path/to/metadata/donor_tissue_samples.tsv}"
ALIGNMENT_DIR="${ALIGNMENT_DIR:-/path/to/alignments}"

# ---- stage thresholds ----
MIN_MEAN_COVERAGE="${MIN_MEAN_COVERAGE:-10}"
MIN_MAPQ="${MIN_MAPQ:-20}"

# ---- stage output ----
WORKDIR="${OUTDIR}/00_data_preparation"
