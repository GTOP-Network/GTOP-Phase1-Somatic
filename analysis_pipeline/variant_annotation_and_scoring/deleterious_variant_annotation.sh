#!/usr/bin/env bash
# Input: GRCh38 VCF with 1-based positions.
# Ensembl VEP; dbNSFP 5.1a; LOFTEE GRCh38.

# ---- 0. Inputs and annotation resources ----
VARIANTS_VCF=/path/to/input/variants.vcf
OUT=/path/to/output/variants.vep.tsv
REF=/path/to/reference/hg38.fa
VEP_CACHE=/path/to/reference/vep
VEP_PLUGINS=/path/to/software/VEP_plugins
DBNSFP=/path/to/reference/dbNSFP5.1a_grch38.gz
LOFTEE=/path/to/software/loftee-grch38
ANCESTOR=/path/to/reference/human_ancestor.fa.gz
GERP=/path/to/reference/phylocsf_gerp.sql

# VEP cache: https://ftp.ensembl.org/pub/
# dbNSFP: https://www.dbnsfp.org/downloads
# LOFTEE resources: https://github.com/konradjk/loftee/tree/grch38

# ---- 1. Transcript consequences, protein predictions and pLoF ----
vep --input_file "$VARIANTS_VCF" --output_file "$OUT" \
    --offline --cache --dir_cache "$VEP_CACHE" \
    --assembly GRCh38 --fasta "$REF" --species homo_sapiens \
    --tab --everything --dir_plugins "$VEP_PLUGINS" \
    --plugin dbNSFP,"$DBNSFP",ALL \
    --plugin LoF,loftee_path:"$LOFTEE",human_ancestor_fa:"$ANCESTOR",conservation_file:"$GERP"
