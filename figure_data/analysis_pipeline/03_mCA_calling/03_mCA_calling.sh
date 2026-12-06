#!/usr/bin/env bash
# Beagle phasing, WhatsHap block correction, observed-genotype export and mCA calling.
# Software: Beagle 5.1; bcftools 1.22; mCAs_WGS e055191 with 32-bit AD patch.
# Autosome model: phase-switch Phred=20 and the SMaHT allelic-bias grid below.
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# ---- 0. Inputs, resources and outputs ----
SAMPLE=sample_id
TISSUE=sample_tissue
BAM=/path/to/input/sample.hg38.bam
GERMLINE_VCF=/path/to/input/germline.vcf.gz
PHASING_METADATA=/path/to/input/phasing_samples.tsv
# Metadata columns: sample, donor, sex, whatshap_vcf, whatshap_sample.
# donor is the exact sample name in GERMLINE_VCF; WhatsHap inputs retain original PS blocks.
BEAGLE_JAR=/path/to/software/beagle/beagle.18May20.d20.jar
PANEL_TEMPLATE=/path/to/reference/1000G/1kGP.{chr}.phased.vcf.gz
MAP_TEMPLATE=/path/to/reference/beagle/plink.{chr}.GRCh38.map
FEMALE_X_MAP=/path/to/reference/beagle/plink.chrX.full.GRCh38.map
PAR_MAP_TEMPLATE=/path/to/reference/beagle/plink.chrX_{par}.GRCh38.map
MIN_GQ=20
PHASING_THREADS=6
BEAGLE_SEED=20261020
REF=/path/to/reference/hg38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
APP=/path/to/software/mCAs_WGS
RESOURCE=/path/to/reference/mCAs_WGS
OUT=/path/to/output/03_mCA
PHASING_OUT="$OUT/phasing"
PHASED_BCF="$PHASING_OUT/without_imputation.corrected.phased.bcf"
GC_MASKS="$RESOURCE/GRCh38.GCmasks.bin"
# Project-generated resources: pooled-donor CNV masks; GCC-specific REF bias;
# cohort PC/baseline prefix; tissue/location prior JSON; sex-aware depth masks.
DONOR_MASK=/path/to/input/donor_cnv_mask.with_blacklist.txt
DEPTH_MASK=/path/to/input/sample.cnv_mask.metadata_sex.txt.gz
REF_BIAS=/path/to/input/cohort_ref_bias.txt.gz
PC_PREFIX=/path/to/input/profiles_20kb.cohort
PRIOR=/path/to/input/copy_number_prior.json
ARTIFACT=/path/to/reference/hg38/15q11-q13.bed
SEX_FILE=/path/to/input/sample_sex.tsv
SEX=F  # F or M, from sample metadata.
SEX_MASK=/path/to/input/sample.sex_chromosome_cnv_mask.txt

# Public references (cohort-specific fitted resources above are not public):
# GRCh38: https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta
# https://data.broadinstitute.org/lohlab/mCAs_WGS/GRCh38.GCmasks.bin
# https://data.broadinstitute.org/lohlab/mCAs_WGS/10k.WGS.ref_bias.txt.gz
# https://data.broadinstitute.org/lohlab/mCAs_WGS/lc_sv_cnv_masks.hg38.bed
# Public PC/baseline files for the existing-PC comparison:
# https://data.broadinstitute.org/lohlab/mCAs_WGS/
# profiles_20kb.maxDiff0.08.isMale{0,1}.{PCs,baselines}.txt
# 1000G phasing panel:
# https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/
# Genetic maps: https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/
# Cytobands used to derive the project's contained-artifact BED:
# https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz

main() {
    [[ "$SAMPLE" != BK161-0378 ]] || return 0
    prepare_phasing_samples
    beagle_phasing
    hybrid_phasing
    export_phased_genotypes
    depth_profiles
    for CHR in chr{1..22}; do
        mCA_calling
        annotate_event_depth
        classify_copy_number
    done
    sex_chromosome_calling
}

# ---- 0.1. Select donors from the tissue manifest ----
function prepare_phasing_samples() {
    python3 "$SCRIPT_DIR/03.3_phasing_inputs.py" samples "$PHASING_METADATA" "$PHASING_OUT"
}

# ---- 0.2. Cohort statistical phasing; full reference, no reference AF filter ----
function beagle_phasing() {
    for scope in chr{1..22} chrX_female PAR1 PAR2; do
        chromosome="$scope"
        region="$scope"
        donor_list="$PHASING_OUT/all.donors.list"
        map="${MAP_TEMPLATE//\{chr\}/$scope}"
        case "$scope" in
            chrX_female)
                chromosome=chrX; region=chrX
                donor_list="$PHASING_OUT/female.donors.list"; map="$FEMALE_X_MAP"
                ;;
            PAR1)
                chromosome=chrX; region=chrX:10001-2781479
                donor_list="$PHASING_OUT/male.donors.list"
                map="${PAR_MAP_TEMPLATE//\{par\}/par1}"
                ;;
            PAR2)
                chromosome=chrX; region=chrX:155701383-156030895
                donor_list="$PHASING_OUT/male.donors.list"
                map="${PAR_MAP_TEMPLATE//\{par\}/par2}"
                ;;
        esac
        [[ -s "$donor_list" ]] || continue
        panel="${PANEL_TEMPLATE//\{chr\}/$chromosome}"
        work="$PHASING_OUT/$scope"
        # These scope directories are prepared before running the template.
        bcftools view -r "$region" -S "$donor_list" -m2 -M2 -v snps,indels -f 'PASS,.' \
            -Ou "$GERMLINE_VCF" \
            | bcftools norm -f "$REF" -c e -Ou \
            | bcftools sort -Ov -o "$work/observed.normalized.vcf"
        python3 "$SCRIPT_DIR/03.3_phasing_inputs.py" clean \
            "$work/observed.normalized.vcf" "$work/observed.clean.vcf"
        # Drop every allele at ambiguous repeated positions before Beagle.
        awk '/^#/ {print;next}
            {if($1==c && $2==p) n++;else {if(n==1) print line;c=$1;p=$2;line=$0;n=1}}
            END {if(n==1) print line}' "$work/observed.clean.vcf" \
            | bcftools +setGT -Ou -- -t q -n . -i "FMT/GQ<$MIN_GQ | FMT/GQ=\".\"" \
            | bcftools +setGT -Ou -- -t a -n u \
            | bcftools +fill-tags -Ou -- -t AN,AC,AF \
            | bcftools view -i 'AN>0 && AC>0 && AC<AN' -Oz -o "$work/target.qc.vcf.gz"
        bcftools index -t "$work/target.qc.vcf.gz"
        bcftools annotate -x INFO,^FMT/GT -Oz -o "$work/target.GT.vcf.gz" "$work/target.qc.vcf.gz"
        bcftools index -t "$work/target.GT.vcf.gz"
        # Whole-X female reference includes both sexes, with haploid GT padding.
        bcftools view -r "$region" -Ov "$panel" \
            | python3 "$SCRIPT_DIR/03.3_phasing_inputs.py" reference \
            | bcftools view -Oz -o "$work/reference.vcf.gz"
        bcftools index -t "$work/reference.vcf.gz"
        java -Xmx24g -jar "$BEAGLE_JAR" \
            gt="$work/target.GT.vcf.gz" ref="$work/reference.vcf.gz" map="$map" \
            chrom="$region" out="$work/beagle" impute=true seed="$BEAGLE_SEED" \
            nthreads="$PHASING_THREADS"
        bcftools reheader -f "$REF.fai" -o "$work/beagle.contigs.vcf.gz" "$work/beagle.vcf.gz"
        bcftools index -t "$work/beagle.contigs.vcf.gz"
        bcftools norm -f "$REF" -c e -Ou "$work/beagle.contigs.vcf.gz" \
            | bcftools sort -Ov -o "$work/beagle.normalized.vcf"
        python3 "$SCRIPT_DIR/03.3_phasing_inputs.py" clean \
            "$work/beagle.normalized.vcf" "$work/beagle.clean.vcf"
        bgzip -c "$work/beagle.clean.vcf" > "$work/beagle.clean.vcf.gz"
        bcftools index -t "$work/beagle.clean.vcf.gz"
    done
}

# ---- 0.3. Refine SNP anchors using WhatsHap PS blocks, then phase observed indels ----
function hybrid_phasing() {
    while IFS=$'\t' read -r donor sex whatshap_vcf whatshap_sample; do
        [[ "$donor" != donor ]] || continue
        for scope in chr{1..22} chrX_female PAR1 PAR2; do
            chromosome="$scope"; region="$scope"
            case "$scope" in
                chrX_female) [[ "$sex" == F ]] || continue; chromosome=chrX; region=chrX ;;
                PAR1) [[ "$sex" == M ]] || continue; chromosome=chrX; region=chrX:10001-2781479 ;;
                PAR2) [[ "$sex" == M ]] || continue; chromosome=chrX; region=chrX:155701383-156030895 ;;
            esac
            work="$PHASING_OUT/$scope/$donor"
            python3 "$SCRIPT_DIR/03.3_phasing_inputs.py" donor-observed \
                "$PHASING_OUT/$scope/observed.clean.vcf" "$donor" "$MIN_GQ" "$work/observed.vcf"
            bcftools view -s "$donor" -Ov "$PHASING_OUT/$scope/beagle.clean.vcf.gz" \
                > "$work/statistical.vcf"
            bcftools view -r "$region" -s "$whatshap_sample" -m2 -M2 -Ou "$whatshap_vcf" \
                | bcftools norm -f "$REF" -c e -Ou \
                | bcftools sort -Ov -o "$work/reads.normalized.vcf"
            python3 "$SCRIPT_DIR/03.3_phasing_inputs.py" clean \
                "$work/reads.normalized.vcf" "$work/reads.vcf" "$donor"
            python3 "$SCRIPT_DIR/03.4_hybrid_phasing.py" \
                "$work/observed.vcf" "$work/statistical.vcf" "$work/reads.vcf" \
                "$work/corrected.vcf" "$MIN_GQ"
            bgzip -c "$work/corrected.vcf" > "$work/corrected.vcf.gz"
            bcftools index -t "$work/corrected.vcf.gz"
        done
    done < "$PHASING_OUT/donors.tsv"
}

# ---- 0.4. Observed-only tissue export, including female whole-X and male PAR phasing ----
function export_phased_genotypes() {
    for chromosome in chr{1..22} chrX chrY; do
        files=()
        while IFS=$'\t' read -r donor sex whatshap_vcf whatshap_sample; do
            [[ "$donor" != donor ]] || continue
            if [[ "$chromosome" == chrX || "$chromosome" == chrY ]]; then
                work="$PHASING_OUT/$chromosome/$donor"
                if [[ "$chromosome" == chrX && "$sex" == F ]]; then
                    file="$PHASING_OUT/chrX_female/$donor/corrected.vcf.gz"
                else
                    bcftools view -r "$chromosome" -s "$donor" -m2 -M2 -Ou "$GERMLINE_VCF" \
                        | bcftools norm -f "$REF" -c e -Ou \
                        | bcftools sort -Ov -o "$work/observed.normalized.vcf"
                    python3 "$SCRIPT_DIR/03.3_phasing_inputs.py" clean \
                        "$work/observed.normalized.vcf" "$work/observed.vcf"
                    python3 "$SCRIPT_DIR/03.5_export_phased_genotypes.py" sex \
                        "$work/observed.vcf" "$sex" "$donor" "$MIN_GQ" "$work/sex.vcf"
                    if [[ "$chromosome" == chrX ]]; then
                        python3 "$SCRIPT_DIR/03.5_export_phased_genotypes.py" overlay \
                            "$work/sex.vcf" "$PHASING_OUT/PAR1/$donor/corrected.vcf" \
                            "$PHASING_OUT/PAR2/$donor/corrected.vcf" "$work/final.vcf"
                    else
                        cp "$work/sex.vcf" "$work/final.vcf"
                    fi
                    bgzip -c "$work/final.vcf" > "$work/final.vcf.gz"
                    bcftools index -t "$work/final.vcf.gz"
                    file="$work/final.vcf.gz"
                fi
            else
                file="$PHASING_OUT/$chromosome/$donor/corrected.vcf.gz"
            fi
            files+=("$file")
        done < "$PHASING_OUT/donors.tsv"
        if (( ${#files[@]} == 1 )); then
            bcftools view -Ob -o "$PHASING_OUT/$chromosome.donors.bcf" "${files[0]}"
        else
            bcftools merge -m none -Ob -o "$PHASING_OUT/$chromosome.donors.bcf" "${files[@]}"
        fi
        python3 "$SCRIPT_DIR/03.5_export_phased_genotypes.py" tissues \
            "$PHASING_METADATA" "$PHASING_OUT/$chromosome.donors.bcf" \
            "$PHASING_OUT/$chromosome.tissues.vcf"
        bcftools view -Ob -o "$PHASING_OUT/$chromosome.tissues.bcf" "$PHASING_OUT/$chromosome.tissues.vcf"
        bcftools index "$PHASING_OUT/$chromosome.tissues.bcf"
    done
    bcftools concat -Ob -o "$PHASED_BCF" "$PHASING_OUT"/chr{1..22}.tissues.bcf \
        "$PHASING_OUT/chrX.tissues.bcf" "$PHASING_OUT/chrY.tissues.bcf"
    bcftools index "$PHASED_BCF"
    # Beagle imputation is used for the phase scaffold only. Reference-only sites
    # and inferred GTs are absent from this observed-genotype export; AD is re-extracted.
}

# ---- 1. Native 1-kb counts and 20-/50-kb GC-corrected depth profiles ----
function depth_profiles() {
    "$APP/bin/countReadsSaveDiscordant" "$SAMPLE" "$BAM" "$GC_MASKS" 1000 "$OUT/$SAMPLE"
    for resolution in 20 50; do
        "$APP/bin/computeDepthProfiles" "$OUT/$SAMPLE.counts.bin.bgz" \
            "$GC_MASKS" "${resolution}e3" "$OUT/${resolution}kb"
        bgzip -c "$OUT/${resolution}kb.profiles.txt" > "$OUT/$SAMPLE.${resolution}kb_profiles.txt.gz"
    done
}

# ---- 2. Observed phased genotypes -> BAM allele depths -> native HMM calls ----
function mCA_calling() {
    # Per-chromosome output directories are prepared before running this template.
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

# ---- 3. PC-adjusted event depth and native 1-kb bin observations ----
function annotate_event_depth() {
    awk 'BEGIN {OFS="\t"} NR>1 {print $1, $3 ":" $4 "-" $5}' \
        "$OUT/$CHR/raw_hmm.calls.tsv" > "$OUT/$CHR/regions.txt"
    if [[ -s "$OUT/$CHR/regions.txt" ]]; then
        "$APP/bin/computeRegionDepthsPCadj" \
            "$OUT/$CHR/regions.txt" "$DEPTH_MASK" "$OUT/$SAMPLE.20kb_profiles.txt.gz" \
            "$PC_PREFIX" "$GC_MASKS" "$OUT/%s.counts.bin.bgz" 0.08 20 \
            "$OUT/$CHR/depth.tsv" "$OUT/$CHR/depth.1kb.tsv"
    fi
    python3 "$SCRIPT_DIR/03.1_annotate_event_depth.py" "$OUT/$CHR" "$SEX_FILE"
}

# ---- 4. Robust depth uncertainty, copy-number posterior and cell fraction ----
function classify_copy_number() {
    python3 "$SCRIPT_DIR/03.2_classify_copy_number.py" "$OUT/$CHR" "$PRIOR" "$ARTIFACT" "$TISSUE"
}

# ---- 5. Female whole-X / male PAR1+PAR2 raw HMM candidates ----
function sex_chromosome_calling() {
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
    gzip -cd "$RESOURCE/10k.WGS.ref_bias.txt.gz" \
        | awk '$1 == "chrX" || $1 == "chr23"' > "$OUT/chrX/ref_bias.txt"
    "$APP/bin/mCAs_WGS" make-calls --cnv-mask "$SEX_MASK" \
        --ref-bias "$OUT/chrX/ref_bias.txt" --phred-phase-switch 40 \
        --bcf "$OUT/chrX/AD.bcf" --bcf-out "$OUT/chrX/allelic_shift.bcf" \
        --calls-out "$OUT/chrX/raw_hmm.calls.tsv"
    # Keep every raw sex-chromosome candidate. Do not apply the autosomal
    # posterior or >=1-Mb rule. Haploid male non-PAR Y has no BAF HMM.
    # Total LOX/LOY phenotypes require separate calibrated depth/PAR1 inference.
}

main "$@"
