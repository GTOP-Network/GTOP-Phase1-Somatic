#!/usr/bin/env bash
# Configuration for stage 05 (somatic xQTL)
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
SOMATIC_VCF="${SOMATIC_VCF:-${OUTDIR}/03_clonal_architecture/vaf/cohort.somatic.vaf.vcf.gz}"
PHENOTYPE_DIR="${PHENOTYPE_DIR:-/path/to/gtop/phenotypes}"
GENOTYPE_PREFIX="${GENOTYPE_PREFIX:-/path/to/gtop/genotypes/gtop}"
COVARIATES="${COVARIATES:-/path/to/gtop/covariates.tsv}"

# ---- model settings ----
FDR_THRESHOLD="${FDR_THRESHOLD:-0.05}"

# ---- stage output ----
WORKDIR="${OUTDIR}/05_somatic_xqtl"
