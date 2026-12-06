#!/usr/bin/env bash
# Generate regulatory predictions, annotate variants and calculate Soma_score.
# Python 3.14.0; pandas 3.0.2; motifbreakR 2.24.0.
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# ---- 0. Inputs and resources ----
MUTATIONS=/path/to/input/mutation.csv
ENCODE=/path/to/reference/encode
OUT=/path/to/output/05_regulatory_scoring
REF=/path/to/reference/hg38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
ONTOLOGY=/path/to/input/tissue_ontology.tsv  # Columns: tissue, ontology_curie.
PROMOTERAI_REFERENCE=/path/to/reference/PromoterAI/promoterai.transcript_scores.tsv.gz
SEI_FRAMEWORK=/path/to/software/sei-framework
ALPHAGENOME="$OUT/alphagenome.tsv"
PROMOTERAI="$OUT/promoterai.tsv"
SEI="$OUT/sei.sequence_class_scores.tsv"
MOTIFBREAKR="$OUT/motifbreakr.tsv"

# Public reference downloads:
# GENCODE v47 annotation: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz
# ENCODE metadata downloads (the File download URL column gives each raw BED URL):
# TF ChIP: https://www.encodeproject.org/metadata/?type=Experiment&assay_title=TF+ChIP-seq&assembly=GRCh38&status=released&files.file_type=bed+idr_ranked_peak
# Footprints: https://www.encodeproject.org/metadata/?type=Annotation&internal_tags=RegulomeDB_2_2&annotation_type=footprints
# Motifs: https://www.encodeproject.org/metadata/?type=Annotation&internal_tags=RegulomeDB_2_2&annotation_type=PWMs&assembly=GRCh38
# Raw BED URL format: https://www.encodeproject.org/files/ENCFF460MLW/@@download/ENCFF460MLW.bed.gz
# ENCODE ATAC/DNase source: https://www.encodeproject.org/search/?type=Experiment&assembly=GRCh38
# Merged BEDs and tissue aliases below are project-derived resources, not public files.
# Model and reference resources:
# AlphaGenome: https://github.com/google-deepmind/alphagenome
# Sei: https://github.com/FunctionLab/sei-framework
# https://zenodo.org/record/4906997/files/sei_model.tar.gz
# https://zenodo.org/record/4906962/files/sei_framework_resources.tar.gz
# PromoterAI precomputed scores (official download requires its license agreement):
# https://github.com/Illumina/PromoterAI
# PROMOTERAI_REFERENCE is the project's transcript-indexed BGZF conversion of those scores.
# JASPAR2022 motifs: https://jaspar.genereg.net/downloads/
# motifbreakR uses MotifDb's human jaspar2022 PWMs and BSgenome.Hsapiens.UCSC.hg38.
# AlphaGenome v1 GeneMaskLFC scoring: https://www.alphagenomedocs.com/colabs/v1/quick_start.html
# Set ALPHAGENOME_API_KEY outside the script; no API key is stored in this code.

main() {
    prepare_prediction_inputs
    alphagenome_prediction
    promoterai_annotation
    sei_prediction
    motifbreakr_prediction
    regulatory_scoring
}

# ---- 1. Prepare current hg38 variants, tissue pairs and motifbreakR SNVs ----
function prepare_prediction_inputs() {
    python3 "$SCRIPT_DIR/05.2_prepare_prediction_inputs.py" "$MUTATIONS" "$REF" "$OUT"
}

# ---- 2. RNA-seq gene-mask AlphaGenome scores, including signed quantiles ----
function alphagenome_prediction() {
    python3 "$SCRIPT_DIR/05.3_generate_alphagenome_scores.py" \
        "$OUT/variant_tissue.tsv" "$ONTOLOGY" "$ALPHAGENOME"
}

# ---- 3. Transcript-level PromoterAI annotation from precomputed scores ----
function promoterai_annotation() {
    python3 "$SCRIPT_DIR/05.4_generate_promoterai_annotations.py" \
        "$OUT/variants.tsv" "$PROMOTERAI_REFERENCE" "$PROMOTERAI"
}

# ---- 4. Sei model inference and histone-adjusted sequence-class effects ----
function sei_prediction() {
    python3 "$SCRIPT_DIR/05.5_generate_sei_scores.py" \
        "$OUT/variants.vcf" "$SEI_FRAMEWORK" "$OUT/sei_predictions" "$SEI"
}

# ---- 5. Strong motif disruption: JASPAR2022, alleleDiff < 0 ----
function motifbreakr_prediction() {
    Rscript "$SCRIPT_DIR/05.6_generate_motifbreakr.R" \
        --batch "$OUT/motif_variants.tsv" 1e-4 > "$MOTIFBREAKR"
}

# ---- 6. Candidate genes and additive Soma_score (0-7) ----
function regulatory_scoring() {
    python3 "$SCRIPT_DIR/05.1_regulatory_scoring.py" "$MUTATIONS" "$ALPHAGENOME" "$PROMOTERAI" "$SEI" "$ENCODE" "$OUT" "$MOTIFBREAKR"
}

main "$@"
