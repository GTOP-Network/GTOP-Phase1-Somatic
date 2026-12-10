#!/usr/bin/env bash
# Somatic CNA calling from observed phased genotypes, without imputation.
# bcftools 1.22; mCAs_WGS e055191 with 32-bit AD patch.
set -euo pipefail

# ---- 0. Inputs, references and parameters ----
SAMPLE=sample_id
SEX=F
BAM=/path/to/input/sample.hg38.bam
PHASED_BCF=/path/to/input/without_imputation.corrected.phased.bcf
REF=/path/to/reference/hg38.fa
APP=/path/to/software/mCAs_WGS
RESOURCE=/path/to/reference/mCAs_WGS
OUT=/path/to/output/02_somatic_CNA/sample_id

GC_MASKS="$RESOURCE/GRCh38.GCmasks.bin"
PC_PREFIX="$RESOURCE/profiles_20kb.maxDiff0.08"
DONOR_MASK=/path/to/input/donor_cnv_mask.with_blacklist.txt
DEPTH_MASK=/path/to/input/sample.cnv_mask.metadata_sex.txt.gz
REF_BIAS=/path/to/input/reestimated_ref_bias.txt.gz

# Public masks, bias counts and PCs: https://data.broadinstitute.org/lohlab/mCAs_WGS/
# DONOR_MASK, DEPTH_MASK and REF_BIAS are fitted cohort inputs.

main() {
    mkdir -p "$OUT"/chr{1..22} "$OUT/chrX"
    depth_profiles
    for CHR in chr{1..22}; do
        extract_allele_depths "$CHR"
        call_autosomal_CNA
        regional_depth
    done
    if [[ "$SEX" == M ]]; then
        extract_allele_depths chrX
    fi
}

# ---- 1. GC-corrected read-depth profiles ----
function depth_profiles() {
    "$APP/bin/countReadsSaveDiscordant" "$SAMPLE" "$BAM" "$GC_MASKS" 1000 "$OUT/$SAMPLE"
    for resolution in 20 50; do
        "$APP/bin/computeDepthProfiles" "$OUT/$SAMPLE.counts.bin.bgz" \
            "$GC_MASKS" "${resolution}e3" "$OUT/${resolution}kb"
        bgzip -c "$OUT/${resolution}kb.profiles.txt" > "$OUT/$SAMPLE.${resolution}kb_profiles.txt.gz"
    done
}

# ---- 2. Allele depths at observed phased sites ----
function extract_allele_depths() {
    local chrom="$1" region="$1"
    if [[ "$chrom" == chrX && "$SEX" == M ]]; then
        region=chrX:10001-2781479,chrX:155701383-156030895
    fi
    bcftools view -r "$region" -s "$SAMPLE" -Ob -o "$OUT/$chrom/phased.bcf" "$PHASED_BCF"
    bcftools index "$OUT/$chrom/phased.bcf"
    TMP_DIR="$OUT/$chrom" bash "$APP/tools/extract_cram_AD.sh" \
        "$SAMPLE" "$chrom" "$OUT/$chrom/phased.bcf" "$REF" "$BAM" "$BAM.bai" \
        | cut -f1-6 > "$OUT/$chrom/$chrom.ADs.$SAMPLE.txt"
    "$APP/bin/mCAs_WGS" prepare-bcf --clear-ADs --write-ADs \
        --het-format-str "$OUT/$chrom/$chrom.ADs.%s.txt" \
        < "$OUT/$chrom/phased.bcf" > "$OUT/$chrom/AD.bcf"
    bcftools index "$OUT/$chrom/AD.bcf"
}

# ---- 3. Autosome HMM calls ----
function call_autosomal_CNA() {
    awk -v c="$CHR" '$2 == c' "$DONOR_MASK" > "$OUT/$CHR/CNVs.txt"
    gzip -cd "$REF_BIAS" | awk -v c="$CHR" '$1 == c' > "$OUT/$CHR/ref_bias.txt"
    "$APP/bin/mCAs_WGS" make-calls \
        --cnv-mask "$OUT/$CHR/CNVs.txt" --ref-bias "$OUT/$CHR/ref_bias.txt" \
        --phred-phase-switch 20 \
        --inv-allelic-bias 6,8,10,15,20,30,50,80,130,210,340,550,890,1440,2330,3770 \
        --bcf "$OUT/$CHR/AD.bcf" --bcf-out "$OUT/$CHR/allelic_shift.bcf" \
        --calls-out "$OUT/$CHR/raw_hmm.calls.tsv"
}

# ---- 4. PC-adjusted event depth ----
function regional_depth() {
    awk 'BEGIN {OFS="\t"} NR>1 {print $1, $3 ":" $4 "-" $5}' \
        "$OUT/$CHR/raw_hmm.calls.tsv" > "$OUT/$CHR/regions.txt"
    if [[ -s "$OUT/$CHR/regions.txt" ]]; then
        "$APP/bin/computeRegionDepthsPCadj" \
            "$OUT/$CHR/regions.txt" "$DEPTH_MASK" "$OUT/$SAMPLE.20kb_profiles.txt.gz" \
            "$PC_PREFIX" "$GC_MASKS" "$OUT/%s.counts.bin.bgz" 0.08 20 \
            "$OUT/$CHR/depth.tsv" "$OUT/$CHR/depth.1kb.tsv"
    fi
}


