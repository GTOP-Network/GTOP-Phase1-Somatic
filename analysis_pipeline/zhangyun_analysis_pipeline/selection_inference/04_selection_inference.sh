#!/usr/bin/env bash
# VAF-based selection inference and coding dN/dS.
# Software: SCIFER 0.0.0.9000; pyABC 0.12.18; MOBSTER 1.0.0; dndscv 0.0.1.0.
# Python 3.14.0; pandas 3.0.2; R 4.5.2; data.table 1.18.4 (local environment).
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# ---- 0. Inputs, model and output ----
MUTATIONS=/path/to/input/mutation.csv
SELECTION_VARIANTS=/path/to/input/selection_variants.tsv
SAMPLE_METADATA=/path/to/input/sample_metadata.tsv
SAMPLES=/path/to/input/samples.txt
OUT=/path/to/output/04_selection
SELECTION_GROUPS="$OUT/sample_selection.tsv"
SCIFER_MODEL=/path/to/software/Clonal_hematopoiesis/Parameter_estimation/Bayesian_fit.R
CANCER_GENES=/path/to/input/cancer_driver_union.tsv
export SCIFER_MODEL

# Public resources:
# SCIFER: https://github.com/VerenaK90/SCIFER
# Model: https://raw.githubusercontent.com/VerenaK90/Clonal_hematopoiesis/main/Parameter_estimation/Bayesian_fit.R
# dndscv hg38 coding reference is bundled with the package:
# https://github.com/im3sanger/dndscv/tree/master/data
# IntOGen driver catalogue: https://www.intogen.org/download
# OncoVar catalogue: https://oncovar.org/
# cancer_driver_union.tsv is a project-derived union (IntOGen/OncoVar/CH genes),
# not a single public reference. Do not substitute an unrelated cancer-gene list.
# Prepared VAF, metadata, sample list and mutation CSV are project inputs.
# Selection groups are computed from the exported SCIFER posterior below.

main() {
    while IFS= read -r SAMPLE; do
        fit_SCIFER
        fit_MOBSTER
    done < "$SAMPLES"
    summarize_SCIFER_probability
    dNdS_inference
}

# ---- 1. High-depth SCIFER model and sequential Monte Carlo ABC ----
function fit_SCIFER() {
    python3 "$SCRIPT_DIR/04.1_fit_SCIFER.py" \
        "$SELECTION_VARIANTS" "$SAMPLE_METADATA" "$OUT" "$SAMPLE"
}

# ---- 2. MOBSTER Beta/Pareto mixtures and explicit Pareto-only K=0 comparison ----
function fit_MOBSTER() {
    Rscript "$SCRIPT_DIR/04.2_fit_MOBSTER.R" "$SELECTION_VARIANTS" "$OUT" "$SAMPLE"
}

# ---- 3. P(clone size >=4%): existing unweighted posterior-particle convention ----
function summarize_SCIFER_probability() {
    Rscript "$SCRIPT_DIR/04.3_summarize_SCIFER_probability.R" \
        "$OUT" "$SAMPLE_METADATA" "$SAMPLES" "$OUT"
}

# ---- 4. dN/dS by selection group, donor-variant deduplication and gene sets ----
function dNdS_inference() {
    Rscript "$SCRIPT_DIR/04.4_dNdS_inference.R" \
        "$MUTATIONS" "$SELECTION_GROUPS" "$OUT" "$CANCER_GENES"
}

main "$@"
