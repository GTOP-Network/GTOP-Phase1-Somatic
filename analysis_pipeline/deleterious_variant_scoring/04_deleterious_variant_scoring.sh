#!/usr/bin/env bash
# Coding-variant annotation and deleteriousness classification.
# Software: Ensembl VEP 113.4, cache 113_GRCh38; dbNSFP 5.1a; CADD 1.7.
# LOFTEE uses its GRCh38 branch.
# Python 3.14.0, pandas 3.0.2 (local scoring environment).
set -euo pipefail

# ---- 0. Inputs, annotation resources and output ----
MUTATIONS=/path/to/input/mutation.csv
REF=/path/to/reference/hg38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
VEP_CACHE=/path/to/reference/vep
DBNSFP=/path/to/reference/dbNSFP/dbNSFP5.1a_grch38.gz
LOFTEE=/path/to/software/loftee-grch38
VEP_PLUGINS=/path/to/software/VEP_plugins  # Contains dbNSFP.pm and LOFTEE LoF.pm.
ANCESTOR=/path/to/reference/loftee/human_ancestor.fa.gz
GERP=/path/to/reference/loftee/phylocsf_gerp.sql
CADD=/path/to/reference/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz
OUT=/path/to/output/04_deleterious_scoring

# Public references:
# GRCh38: https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta
# VEP cache 113: https://ftp.ensembl.org/pub/release-113/variation/indexed_vep_cache/homo_sapiens_vep_113_GRCh38.tar.gz
# dbNSFP 5.1a: https://www.dbnsfp.org/downloads (select 5.1a; hg38 is the source assembly).
# LOFTEE GRCh38 resources and download instructions:
# https://github.com/konradjk/loftee/tree/grch38
# https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/human_ancestor.fa.gz
# https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/loftee.sql.gz
# CADD 1.7 SNVs and matching tabix index:
# https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz
# https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz.tbi
# The unified mutation/infiltration CSV is project generated, not a public reference.

main() {
    functional_annotation

}



# ---- 2. Transcript consequences, protein predictions and high-confidence pLoF ----
function functional_annotation() {
    vep --input_file "$OUT/variants.vcf" --output_file "$OUT/variants.vep.tsv" \
        --offline --cache --cache_version 113 --dir_cache "$VEP_CACHE" \
        --assembly GRCh38 --fasta "$REF" --species homo_sapiens \
        --tab --everything --fork 48 \
        --dir_plugins "$VEP_PLUGINS" \
        --plugin dbNSFP,"$DBNSFP",ALL \
        --plugin LoF,loftee_path:"$LOFTEE",human_ancestor_fa:"$ANCESTOR",conservation_file:"$GERP"
}


main "$@"
