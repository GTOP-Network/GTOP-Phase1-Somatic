#!/usr/bin/env bash
# Beagle phasing, WhatsHap block correction, observed-genotype export and mCA calling.
# Software: Beagle 5.1; bcftools 1.22; mCAs_WGS e055191 with 32-bit AD patch.
# Actual figure branch: existing_pcs / without_imputation; UKB classification.
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# ---- 0. Inputs, resources and outputs ----
SAMPLE=sample_id
DONOR=donor_id
TISSUE=sample_tissue
BAM=/path/to/input/sample.hg38.bam
PHASING_INPUT=/path/to/input/phasing
DONORS=/path/to/input/phasing_donors.tsv  # Columns: donor, sex (F or M).
PHASING_METADATA=/path/to/input/phasing_samples.tsv  # Columns: sample, donor.
# Scope inputs: target.GT.vcf.gz, reference.vcf.gz; donor inputs: observed.vcf, reads.vcf.
# reads.vcf retains WhatsHap PS; supply observed chrX/chrY separately.
BEAGLE_JAR=/path/to/software/beagle/beagle.18May20.d20.jar
MAP_TEMPLATE=/path/to/reference/beagle/plink.{chr}.GRCh38.map
FEMALE_X_MAP=/path/to/reference/beagle/plink.chrX.full.GRCh38.map
PAR_MAP_TEMPLATE=/path/to/reference/beagle/plink.chrX_{par}.GRCh38.map
MIN_GQ=20
PHASING_THREADS=6
BEAGLE_SEED=20261020
REF=/path/to/reference/hg38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
APP=/path/to/software/mCAs_WGS
RESOURCE=/path/to/reference/mCAs_WGS
OUT=/path/to/output/02_mCA/existing_pcs/without_imputation/sample_id
PHASING_OUT=/path/to/output/02_mCA/phasing
LOY_OUT=/path/to/output/02_mCA/existing_pcs/without_imputation/LOY
SAMPLE_RESULTS=/path/to/input/sample_results.tsv  # sample, donor, sex, result_dir; PAR1 counts only.
PAR1_PHASE_MAP=/path/to/input/long_read_PAR1_phase_map.tsv
# PAR1 map columns: donor,pos,ref,alt,phase_set,hap1_allele (long-read WhatsHap blocks).
PHASED_BCF="$PHASING_OUT/without_imputation.corrected.phased.bcf"
GC_MASKS="$RESOURCE/GRCh38.GCmasks.bin"
# Supply fitted cohort masks/REF bias; retain public depth PCs and baselines.
DONOR_MASK=/path/to/input/donor_cnv_mask.with_blacklist.txt
DEPTH_MASK=/path/to/input/sample.cnv_mask.metadata_sex.txt.gz
REF_BIAS=/path/to/input/reestimated_ref_bias.txt.gz
PC_PREFIX="$RESOURCE/profiles_20kb.maxDiff0.08"
ARTIFACT=/path/to/reference/hg38/15q11-q13.bed
SEX_FILE=/path/to/input/sample_sex.tsv
SEX=F  # F or M, from sample metadata.
SEX_MASK=/path/to/input/sample.sex_chromosome_cnv_mask.txt  # Optional x_candidates only.

# Public references (cohort-specific fitted resources above are not public):
# GRCh38: https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta
# https://data.broadinstitute.org/lohlab/mCAs_WGS/GRCh38.GCmasks.bin
# https://data.broadinstitute.org/lohlab/mCAs_WGS/10k.WGS.ref_bias.txt.gz
# https://data.broadinstitute.org/lohlab/mCAs_WGS/lc_sv_cnv_masks.hg38.bed
# Public PCs/baselines: https://data.broadinstitute.org/lohlab/mCAs_WGS/
# profiles_20kb.maxDiff0.08.isMale{0,1}.{PCs,baselines}.txt
# 1000G phasing panel:
# https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/
# Genetic maps: https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/
# Cytobands for the contained-artifact BED:
# https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz

# Run phasing once and sample once per prepared sample.
# The cohort step only pools male PAR1 counts to infer LOY; it does not merge mCA events.
source "$SCRIPT_DIR/02.1_phase_genotypes.sh"

main() {
    case "${1:-sample}" in
        phasing)
            beagle_phasing
            hybrid_phasing
            export_phased_genotypes
            ;;
        sample)
            mkdir -p "$OUT"/chr{1..22} "$OUT/chrX"
            depth_profiles
            for CHR in chr{1..22}; do
                mCA_calling
                classify_autosomal_calls
            done
            if [[ "$SEX" == M ]]; then
                prepare_X_allele_depths
                par1_allele_counts
            fi
            ;;
        cohort)
            infer_PAR1_LOY
            ;;
        x_candidates)
            mkdir -p "$OUT/chrX"
            prepare_X_allele_depths
            raw_X_PAR_candidates
            ;;
        *) printf 'Usage: %s {phasing|sample|cohort|x_candidates}\n' "$0" >&2; return 2 ;;
    esac
}

# ---- 4. Native 1-kb counts and 20-/50-kb GC-corrected depth profiles ----
function depth_profiles() {
    "$APP/bin/countReadsSaveDiscordant" "$SAMPLE" "$BAM" "$GC_MASKS" 1000 "$OUT/$SAMPLE"
    for resolution in 20 50; do
        "$APP/bin/computeDepthProfiles" "$OUT/$SAMPLE.counts.bin.bgz" \
            "$GC_MASKS" "${resolution}e3" "$OUT/${resolution}kb"
        bgzip -c "$OUT/${resolution}kb.profiles.txt" > "$OUT/$SAMPLE.${resolution}kb_profiles.txt.gz"
    done
}

# ---- 5. Observed phased genotypes -> BAM allele depths -> native HMM calls ----
function mCA_calling() {
    bcftools view -r "$CHR" -s "$SAMPLE" -Ob -o "$OUT/$CHR/phased.bcf" "$PHASED_BCF"
    bcftools index "$OUT/$CHR/phased.bcf"
    TMP_DIR="$OUT/$CHR" bash "$APP/tools/extract_cram_AD.sh" \
        "$SAMPLE" "$CHR" "$OUT/$CHR/phased.bcf" "$REF" "$BAM" "$BAM.bai" \
        | cut -f1-6 > "$OUT/$CHR/$CHR.ADs.$SAMPLE.txt"
    "$APP/bin/mCAs_WGS" prepare-bcf --clear-ADs --write-ADs \
        --het-format-str "$OUT/$CHR/$CHR.ADs.%s.txt" \
        < "$OUT/$CHR/phased.bcf" > "$OUT/$CHR/AD.bcf"
    bcftools index "$OUT/$CHR/AD.bcf"
    awk -v c="$CHR" '$2 == c' "$DONOR_MASK" > "$OUT/$CHR/CNVs.txt"
    gzip -cd "$REF_BIAS" | awk -v c="$CHR" '$1 == c' > "$OUT/$CHR/ref_bias.txt"
    "$APP/bin/mCAs_WGS" make-calls \
        --cnv-mask "$OUT/$CHR/CNVs.txt" --ref-bias "$OUT/$CHR/ref_bias.txt" \
        --phred-phase-switch 20 \
        --inv-allelic-bias 6,8,10,15,20,30,50,80,130,210,340,550,890,1440,2330,3770 \
        --bcf "$OUT/$CHR/AD.bcf" --bcf-out "$OUT/$CHR/allelic_shift.bcf" \
        --calls-out "$OUT/$CHR/raw_hmm.calls.tsv"
}

# ---- 6. PC-adjusted depth, autosomal event filtering and classification ----
function classify_autosomal_calls() {
    awk 'BEGIN {OFS="\t"} NR>1 {print $1, $3 ":" $4 "-" $5}' \
        "$OUT/$CHR/raw_hmm.calls.tsv" > "$OUT/$CHR/regions.txt"
    if [[ -s "$OUT/$CHR/regions.txt" ]]; then
        "$APP/bin/computeRegionDepthsPCadj" \
            "$OUT/$CHR/regions.txt" "$DEPTH_MASK" "$OUT/$SAMPLE.20kb_profiles.txt.gz" \
            "$PC_PREFIX" "$GC_MASKS" "$OUT/%s.counts.bin.bgz" 0.08 20 \
            "$OUT/$CHR/depth.tsv" "$OUT/$CHR/depth.1kb.tsv"
    fi
    python3 "$SCRIPT_DIR/02.4_classify_copy_number.py" \
        "$OUT/$CHR" "$ARTIFACT" "$TISSUE" "$SEX_FILE"
}

# ---- 7. Re-extract X/PAR allele depths from the tissue BAM ----
function prepare_X_allele_depths() {
    region=chrX
    [[ "$SEX" != M ]] || region=chrX:10001-2781479,chrX:155701383-156030895
    bcftools view -r "$region" -s "$SAMPLE" -Ob -o "$OUT/chrX/phased.bcf" "$PHASED_BCF"
    bcftools index "$OUT/chrX/phased.bcf"
    TMP_DIR="$OUT/chrX" bash "$APP/tools/extract_cram_AD.sh" \
        "$SAMPLE" chrX "$OUT/chrX/phased.bcf" "$REF" "$BAM" "$BAM.bai" \
        | cut -f1-6 > "$OUT/chrX/chrX.ADs.$SAMPLE.txt"
    "$APP/bin/mCAs_WGS" prepare-bcf --clear-ADs --write-ADs \
        --het-format-str "$OUT/chrX/chrX.ADs.%s.txt" \
        < "$OUT/chrX/phased.bcf" > "$OUT/chrX/AD.bcf"
    bcftools index "$OUT/chrX/AD.bcf"
}

# ---- 8. Optional raw X/PAR candidates; independent of the PAR1 LOY endpoint ----
function raw_X_PAR_candidates() {
    gzip -cd "$RESOURCE/10k.WGS.ref_bias.txt.gz" \
        | awk '$1 == "chrX" || $1 == "chr23"' > "$OUT/chrX/ref_bias.txt"
    "$APP/bin/mCAs_WGS" make-calls --cnv-mask "$SEX_MASK" \
        --ref-bias "$OUT/chrX/ref_bias.txt" --phred-phase-switch 40 \
        --bcf "$OUT/chrX/AD.bcf" --bcf-out "$OUT/chrX/allelic_shift.bcf" \
        --calls-out "$OUT/chrX/raw_hmm.calls.tsv"
}

# ---- 9. Read-backed PAR1 haplotype counts, using the actual public X REF-bias ----
function par1_allele_counts() {
    python3 "$SCRIPT_DIR/02.5_infer_PAR1_LOY.py" sample \
        --sample "$SAMPLE" --donor "$DONOR" --ad-bcf "$OUT/chrX/AD.bcf" \
        --ref-bias-file "$RESOURCE/10k.WGS.ref_bias.txt.gz" \
        --par1-phase-map "$PAR1_PHASE_MAP" --output "$OUT/PAR1.counts.json"
}

# ---- 10. Pool tissues within donor/phase-set to orient Y, then CF = 1 - Y/X ----
function infer_PAR1_LOY() {
    python3 "$SCRIPT_DIR/02.5_infer_PAR1_LOY.py" cohort "$SAMPLE_RESULTS" "$LOY_OUT"
}

main "$@"
