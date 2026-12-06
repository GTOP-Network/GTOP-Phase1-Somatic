#!/usr/bin/env bash
# Configuration for stage 02 (filtering and annotation)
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
CANDIDATE_VCF="${CANDIDATE_VCF:-${OUTDIR}/01_somatic_variant_calling/consensus/cohort.somatic.candidates.vcf.gz}"
EVIDENCE_TABLE="${EVIDENCE_TABLE:-${OUTDIR}/01_somatic_variant_calling/consensus/evidence.tsv.gz}"
VEP_CACHE="${VEP_CACHE:-/path/to/vep/cache}"
VEP_ASSEMBLY="${VEP_ASSEMBLY:-GRCh38}"
GTOP_GTF="${GTOP_GTF:-/path/to/annotation/gtop_transcripts.gtf}"

# ---- stage thresholds ----
MIN_TUMOR_DEPTH="${MIN_TUMOR_DEPTH:-10}"
MIN_VAF="${MIN_VAF:-0.01}"

# ---- stage output ----
WORKDIR="${OUTDIR}/02_filtering_annotation"
