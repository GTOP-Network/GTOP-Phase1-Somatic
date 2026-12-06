#!/usr/bin/env bash
# VAF-based selection inference and coding dN/dS.
# Software: SCIFER 0.0.0.9000; pyABC 0.12.18; MOBSTER 1.0.0; dndscv 0.0.1.0.
# Python 3.14.0; pandas 3.0.2; R 4.5.2; data.table 1.18.4 (local environment).
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# ---- 0. Inputs, model and output ----
MUTATIONS=/path/to/input/mutation.csv
DEPTHS=/path/to/input/sample_depth.tsv
OUT=/path/to/output/06_selection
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
# The current mutation/infiltration CSV and measured depths are project inputs.

main() {
    prepare_selection_inputs
    while IFS= read -r SAMPLE; do
        fit_SCIFER
        fit_MOBSTER
    done < "$OUT/samples.txt"
    summarize_selection
    dNdS_inference
}

# ---- 1. Current mutation universe, VAF priority and tissue-sharing policy ----
function prepare_selection_inputs() {
    python3 "$SCRIPT_DIR/06.1_prepare_selection_inputs.py" "$MUTATIONS" "$DEPTHS" "$OUT"
}

# ---- 2. High-depth SCIFER model and sequential Monte Carlo ABC ----
function fit_SCIFER() {
    python3 "$SCRIPT_DIR/06.2_fit_SCIFER.py" "$OUT" "$SAMPLE"
}

# ---- 3. MOBSTER Beta/Pareto mixtures and explicit Pareto-only K=0 comparison ----
function fit_MOBSTER() {
    Rscript "$SCRIPT_DIR/06.3_fit_MOBSTER.R" "$OUT" "$SAMPLE"
}

# ---- 4. Posterior clone size and consensus sample classification ----
function summarize_selection() {
    python3 "$SCRIPT_DIR/06.4_summarize_selection.py" "$OUT"
}

# ---- 5. dN/dS by selection group, donor-variant deduplication and gene sets ----
function dNdS_inference() {
    Rscript "$SCRIPT_DIR/06.5_dNdS_inference.R" "$MUTATIONS" "$OUT" "$CANCER_GENES"
}

main "$@"
