#!/usr/bin/env bash
# Sourced by 02_mCA_calling.sh; uses its phasing inputs, references and outputs.
# Beagle 5.1; original WhatsHap blocks supplied as reads.vcf.

# ---- 1. Cohort statistical phasing from prepared targets and references ----
function beagle_phasing() {
    for scope in chr{1..22} chrX_female PAR1 PAR2; do
        region="$scope"
        donor_list="$PHASING_INPUT/all.donors.list"
        map="${MAP_TEMPLATE//\{chr\}/$scope}"
        case "$scope" in
            chrX_female)
                region=chrX
                donor_list="$PHASING_INPUT/female.donors.list"; map="$FEMALE_X_MAP"
                ;;
            PAR1)
                region=chrX:10001-2781479
                donor_list="$PHASING_INPUT/male.donors.list"
                map="${PAR_MAP_TEMPLATE//\{par\}/par1}"
                ;;
            PAR2)
                region=chrX:155701383-156030895
                donor_list="$PHASING_INPUT/male.donors.list"
                map="${PAR_MAP_TEMPLATE//\{par\}/par2}"
                ;;
        esac
        [[ -s "$donor_list" ]] || continue
        work="$PHASING_OUT/$scope"
        mkdir -p "$work"
        java -Xmx24g -jar "$BEAGLE_JAR" \
            gt="$PHASING_INPUT/$scope/target.GT.vcf.gz" \
            ref="$PHASING_INPUT/$scope/reference.vcf.gz" map="$map" \
            chrom="$region" out="$work/beagle" impute=true seed="$BEAGLE_SEED" \
            nthreads="$PHASING_THREADS"
        bcftools reheader -f "$REF.fai" -o "$work/beagle.contigs.vcf.gz" "$work/beagle.vcf.gz"
        bcftools index -t "$work/beagle.contigs.vcf.gz"
        bcftools norm -f "$REF" -c e -Ou "$work/beagle.contigs.vcf.gz" \
            | bcftools sort -Ov -o "$work/beagle.normalized.vcf"
    done
}

# ---- 2. Refine SNP anchors using WhatsHap PS blocks, then phase observed indels ----
function hybrid_phasing() {
    while IFS=$'\t' read -r donor sex; do
        [[ "$donor" != donor ]] || continue
        for scope in chr{1..22} chrX_female PAR1 PAR2; do
            case "$scope" in
                chrX_female) [[ "$sex" == F ]] || continue ;;
                PAR1|PAR2) [[ "$sex" == M ]] || continue ;;
            esac
            work="$PHASING_OUT/$scope/$donor"
            mkdir -p "$work"
            bcftools view -s "$donor" -Ov "$PHASING_OUT/$scope/beagle.normalized.vcf" \
                > "$work/statistical.vcf"
            python3 "$SCRIPT_DIR/02.2_hybrid_phasing.py" \
                "$PHASING_INPUT/$scope/$donor/observed.vcf" "$work/statistical.vcf" \
                "$PHASING_INPUT/$scope/$donor/reads.vcf" "$work/corrected.vcf" "$MIN_GQ"
            bgzip -c "$work/corrected.vcf" > "$work/corrected.vcf.gz"
            bcftools index -t "$work/corrected.vcf.gz"
        done
    done < "$DONORS"
}

# ---- 3. Observed-only tissue export, including female whole-X and male PAR phasing ----
function export_phased_genotypes() {
    for chromosome in chr{1..22} chrX chrY; do
        files=()
        while IFS=$'\t' read -r donor sex; do
            [[ "$donor" != donor ]] || continue
            if [[ "$chromosome" == chrX || "$chromosome" == chrY ]]; then
                work="$PHASING_OUT/$chromosome/$donor"
                mkdir -p "$work"
                if [[ "$chromosome" == chrX && "$sex" == F ]]; then
                    file="$PHASING_OUT/chrX_female/$donor/corrected.vcf.gz"
                else
                    python3 "$SCRIPT_DIR/02.3_export_phased_genotypes.py" sex \
                        "$PHASING_INPUT/$chromosome/$donor/observed.vcf" \
                        "$sex" "$donor" "$MIN_GQ" "$work/sex.vcf"
                    if [[ "$chromosome" == chrX ]]; then
                        python3 "$SCRIPT_DIR/02.3_export_phased_genotypes.py" overlay \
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
            files[${#files[@]}]="$file"
        done < "$DONORS"
        if (( ${#files[@]} == 1 )); then
            bcftools view -Ob -o "$PHASING_OUT/$chromosome.donors.bcf" "${files[0]}"
        else
            bcftools merge -m none -Ob -o "$PHASING_OUT/$chromosome.donors.bcf" "${files[@]}"
        fi
        python3 "$SCRIPT_DIR/02.3_export_phased_genotypes.py" tissues \
            "$PHASING_METADATA" "$PHASING_OUT/$chromosome.donors.bcf" \
            "$PHASING_OUT/$chromosome.tissues.vcf"
        bcftools view -Ob -o "$PHASING_OUT/$chromosome.tissues.bcf" "$PHASING_OUT/$chromosome.tissues.vcf"
        bcftools index "$PHASING_OUT/$chromosome.tissues.bcf"
    done
    bcftools concat -Ob -o "$PHASED_BCF" "$PHASING_OUT"/chr{1..22}.tissues.bcf \
        "$PHASING_OUT/chrX.tissues.bcf" "$PHASING_OUT/chrY.tissues.bcf"
    bcftools index "$PHASED_BCF"
    # Export observed GT/PS only; re-extract AD from each tissue BAM.
}

