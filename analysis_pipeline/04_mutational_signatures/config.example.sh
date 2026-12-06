#!/usr/bin/env bash
# Configuration for stage 04 (mutational signatures)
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
SIGNATURE_REFERENCE="${SIGNATURE_REFERENCE:-/path/to/resources/signatures_reference.tsv}"

# ---- extraction settings ----
MIN_MUTATIONS_PER_SAMPLE="${MIN_MUTATIONS_PER_SAMPLE:-100}"
MAX_SIGNATURES="${MAX_SIGNATURES:-10}"

# ---- stage output ----
WORKDIR="${OUTDIR}/04_mutational_signatures"
