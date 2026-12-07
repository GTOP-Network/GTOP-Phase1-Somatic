#!/usr/bin/env bash
# Coding-variant annotation and regulatory effect predictions.
# Software: Ensembl VEP; dbNSFP 5.1a; CADD 1.7.
# LOFTEE uses its GRCh38 branch; motifbreakR 2.24.0.
# Python 3.14.0; pandas 3.0.2.
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# ---- 0. Inputs, annotation resources and output ----
VARIANTS_VCF=/path/to/input/variants.vcf
VARIANT_TISSUE=/path/to/input/variant_tissue.tsv
MOTIF_VARIANTS=/path/to/input/motif_variants.tsv
OUT=/path/to/output/03_variant_scoring

REF=/path/to/reference/hg38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
VEP_CACHE=/path/to/reference/vep
DBNSFP=/path/to/reference/dbNSFP/dbNSFP5.1a_grch38.gz
LOFTEE=/path/to/software/loftee-grch38
VEP_PLUGINS=/path/to/software/VEP_plugins  # Contains dbNSFP.pm and LOFTEE LoF.pm.
ANCESTOR=/path/to/reference/loftee/human_ancestor.fa.gz
GERP=/path/to/reference/loftee/phylocsf_gerp.sql
CADD=/path/to/reference/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz

ONTOLOGY=/path/to/input/tissue_ontology.tsv  # Columns: tissue, ontology_curie.
PROMOTERAI_PRECOMPUTED=/path/to/reference/PromoterAI/promoterai.transcript_scores.tsv.gz
SEI_FRAMEWORK=/path/to/software/sei-framework
ALPHAGENOME="$OUT/alphagenome.tsv"
SEI="$OUT/sei.sequence_class_scores.tsv"
MOTIFBREAKR="$OUT/motifbreakr.tsv"
PROMOTERAI="$OUT/promoterai.tsv"

# Public references:
# GRCh38: https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta
# VEP caches: https://ftp.ensembl.org/pub/ (select the release matching the installed VEP).
# dbNSFP 5.1a: https://www.dbnsfp.org/downloads (select 5.1a; hg38 is the source assembly).
# LOFTEE GRCh38 resources and download instructions:
# https://github.com/konradjk/loftee/tree/grch38
# https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/human_ancestor.fa.gz
# https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/loftee.sql.gz
# CADD 1.7 SNVs and matching tabix index:
# https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz
# https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz.tbi

# Model and reference resources:
# AlphaGenome: https://github.com/google-deepmind/alphagenome
# Sei: https://github.com/FunctionLab/sei-framework
# https://zenodo.org/record/4906997/files/sei_model.tar.gz
# https://zenodo.org/record/4906962/files/sei_framework_resources.tar.gz
# PromoterAI precomputed scores (official download requires its license agreement):
# https://github.com/Illumina/PromoterAI
# PROMOTERAI_PRECOMPUTED is the transcript-indexed BGZF conversion of those scores.
# Columns: chrom,pos,ref,alt,gene,gene_id,transcript_id,strand,tss_pos,promoterAI.
# A matching tabix index is required; use chr-prefixed GRCh38 contigs in both inputs.
# JASPAR2022 motifs: https://jaspar.genereg.net/downloads/
# motifbreakR uses MotifDb's human jaspar2022 PWMs and BSgenome.Hsapiens.UCSC.hg38.
# AlphaGenome v1 GeneMaskLFC scoring: https://www.alphagenomedocs.com/colabs/v1/quick_start.html
# Set ALPHAGENOME_API_KEY outside the script; no API key is stored in this code.

main() {
    mkdir -p "$OUT"
    functional_annotation
    alphagenome_prediction
    sei_prediction
    motifbreakr_prediction
    promoterai_lookup
}

# ---- 1. Transcript consequences, protein predictions and high-confidence pLoF ----
function functional_annotation() {
    vep --input_file "$VARIANTS_VCF" --output_file "$OUT/variants.vep.tsv" \
        --offline --cache --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 --fasta "$REF" --species homo_sapiens \
        --tab --everything --fork 48 \
        --dir_plugins "$VEP_PLUGINS" \
        --plugin dbNSFP,"$DBNSFP",ALL \
        --plugin LoF,loftee_path:"$LOFTEE",human_ancestor_fa:"$ANCESTOR",conservation_file:"$GERP"
}

# ---- 2. RNA-seq gene-mask AlphaGenome scores, including signed quantiles ----
function alphagenome_prediction() {
    python3 "$SCRIPT_DIR/03.1_generate_alphagenome_scores.py" \
        "$VARIANT_TISSUE" "$ONTOLOGY" "$ALPHAGENOME"
}

# ---- 3. Sei model inference and histone-adjusted sequence-class effects ----
function sei_prediction() {
    python3 "$SCRIPT_DIR/03.2_generate_sei_scores.py" \
        "$VARIANTS_VCF" "$SEI_FRAMEWORK" "$OUT/sei_predictions" "$SEI"
}

# ---- 4. Strong JASPAR2022 motif effects ----
function motifbreakr_prediction() {
    Rscript "$SCRIPT_DIR/03.3_generate_motifbreakr.R" \
        "$MOTIF_VARIANTS" 1e-4 > "$MOTIFBREAKR"
}

# ---- 5. Exact-allele lookup of precomputed PromoterAI transcript scores ----
function promoterai_lookup() {
    # Query each allele once; retain all matching transcripts without score filtering.
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$VARIANTS_VCF" \
        | awk 'BEGIN {FS=OFS="\t"} {n=split($4,alt,","); for(i=1;i<=n;i++) print $1,$2,$3,alt[i]}' \
        | sort -u > "$OUT/promoterai.variants.tsv"
    awk 'BEGIN {FS=OFS="\t"} {print $1,$2-1,$2}' "$OUT/promoterai.variants.tsv" \
        | sort -u > "$OUT/promoterai.regions.bed"
    printf 'chrom\tpos\tref\talt\tgene\tgene_id\ttranscript_id\tstrand\ttss_pos\tpromoterAI\n' > "$PROMOTERAI"
    tabix -R "$OUT/promoterai.regions.bed" "$PROMOTERAI_PRECOMPUTED" \
        | awk 'BEGIN {FS=OFS="\t"}
            NR==FNR {alleles[$1 FS $2 FS $3 FS $4]=1; next}
            ($1 FS $2 FS $3 FS $4) in alleles' "$OUT/promoterai.variants.tsv" - >> "$PROMOTERAI"
}

main "$@"
