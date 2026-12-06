#!/usr/bin/env bash
# Method-display SNV/indel calling/filtering and SV calling/consolidation.
# Software confirmed in GTOP paths: DeepSomatic 1.10; longcallD 0.0.11.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# ---- 0. Inputs, references and parameters ----
sample=sample
donor=donor  # Biological individual; used to exclude self from the HPRC panel.
INPUT_ROOT=/path/to/input/alignments
REFERENCE_ROOT=/path/to/reference
EVIDENCE_ROOT=/path/to/input/GTOP_evidence
SNV_OUT=/path/to/output/02_variants/SNV
SV_OUT=/path/to/output/02_variants/SV
SAMPLES=/path/to/input/sv_samples.tsv  # Header: sample<TAB>bam; one donor per run.
TANDEM_REPEATS=/path/to/reference/GRCh38/human_GRCh38_no_alt_analysis_set.trf.bed
SIF_PATH_DEEPSOMATIC=/path/to/software/deepsomatic_1.10.sif
SIF_PATH_CLAIRS=/path/to/software/clairs-to.sif
LONGCALLD_BIN=/path/to/software/longcallD-v0.0.11/longcallD
MEI_REFERENCE=/path/to/software/longcallD-v0.0.11/AluY_L1_SVA_cons_noPA.fa
SINGULARITY_BIN=singularity
BCFTOOLS_BIN=bcftools
MODEL_TYPE=PACBIO_TUMOR_ONLY
THREADS=32
threads="$THREADS"

# HPRC: prebuilt canonical 31-mer databases; candidate BEDs use the selected reference.
HPRC_DATABASES=/path/to/input/hprc_databases.tsv  # donor, haplotype, database
HPRC_DSA_DB=/path/to/reference/DSA/donor.canonical31.jf
HPRC_CONTROL_FASTA="$REFERENCE_ROOT/DSA/genome.fa"
HPRC_CONTROL_BEDS="$REFERENCE_ROOT/DSA/hprc_annotations"
HPRC_DSA_ANCHOR="$SNV_OUT/hprc/DSA"  # Same-donor summary.json and joint_tests.tsv.
HPRC_CONTROLS=100000
HPRC_SEED=20261109
HPRC_PSEUDOCOUNT=1
HPRC_EMPIRICAL_P=0.1
HPRC_FDR=0.05
HPRC_EXPECT_DATABASES=464
JELLYFISH_BIN=/path/to/software/jellyfish/bin/jellyfish
CXX_BIN=/path/to/software/jellyfish/bin/x86_64-conda-linux-gnu-c++
JELLYFISH_INCLUDE=/path/to/software/jellyfish/include/jellyfish-2.3.1
JELLYFISH_LIBRARY=/path/to/software/jellyfish/lib/libjellyfish-2.0.a
JELLYFISH_LIBDIR=/path/to/software/jellyfish/lib

# Public references and software/model distributions:
# GRCh38: https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta
# CHM13: https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chm13v2.0.fa.gz
# TRF: https://raw.githubusercontent.com/PacificBiosciences/pbsv/master/annotations/human_GRCh38_no_alt_analysis_set.trf.bed
# https://github.com/google/deepsomatic ; https://github.com/HKU-BAL/ClairS-TO
# https://github.com/yangao07/longcallD/releases/download/v0.0.11/longcallD-v0.0.11_x64-linux.tar.gz
# https://github.com/ACEnglish/kanpig ; https://github.com/ACEnglish/truvari
# Jellyfish: https://github.com/gmarcais/Jellyfish
# HPRC assemblies: https://github.com/human-pangenomics/HPRC
# DSA, masks, native population AF, HAL/chain mapping, reads and coverage
# evidence are project-generated inputs in the selected reference and HPRC allele direction.

main() {
    if [[ $# -ne 2 ]] || [[ "$1" != --reference ]]; then
        printf 'Usage: %s --reference DSA|CHM13|GRCh38\n' "$0" >&2
        return 2
    fi
    case "$2" in
        DSA|CHM13|GRCh38) reference="$2" ;;
        *) printf 'Unsupported reference: %s\n' "$2" >&2; return 2 ;;
    esac
    snv_calling
    caller_consensus
    snv_stage1_filtering
    hprc_filtering
    snv_read_filtering
    sv_calling
    consolidate_callsets
    genotype_and_collapse
    chmod -R 755 "$SNV_OUT" "$SV_OUT"
}

# ---- 1. Call the selected reference using the current GTOP caller parameters ----
snv_calling() {
    REFERENCE_FASTA="$REFERENCE_ROOT/$reference/genome.fa"
    bam="$INPUT_ROOT/$reference/$sample.align.bam"
    regions_bed="$REFERENCE_ROOT/$reference/calling_regions.bed"
    CALLING_POPULATION_VCF="$REFERENCE_ROOT/$reference/population_AF.vcf.gz"
    bind_paths="$INPUT_ROOT,$REFERENCE_ROOT,$SNV_OUT"
    work_dir="$SNV_OUT/calling/$reference/DeepSomatic"
    SIF_PATH="$SIF_PATH_DEEPSOMATIC"
    run_deepsomatic
    work_dir="$SNV_OUT/calling/$reference/Clairs"
    SIF_PATH="$SIF_PATH_CLAIRS"
    run_clairs
    work_dir="$SNV_OUT/calling/$reference/longcallD"
    run_longcalld
}

run_deepsomatic() {
    local make_examples_extra_args="vsc_min_fraction_snps=0,vsc_min_fraction_indels=0,vsc_min_count_snps=1,vsc_min_count_indels=1,filter_low_vaf_candidates=false,low_vaf_threshold=0"
    if [[ -n "$CALLING_POPULATION_VCF" ]]; then
        make_examples_extra_args+=",population_vcfs=$CALLING_POPULATION_VCF"
    fi
    "$SINGULARITY_BIN" exec \
        --bind "$bind_paths" \
        "$SIF_PATH" \
        run_deepsomatic \
        --regions="$regions_bed" \
        --model_type="$MODEL_TYPE" \
        --ref="$REFERENCE_FASTA" \
        --reads_tumor="$bam" \
        --output_vcf="$work_dir/$sample.deepsomatic.vcf.gz" \
        --sample_name_tumor="$sample" \
        --num_shards="$threads" \
        --logging_dir="$work_dir/logs" \
        --intermediate_results_dir="$work_dir/intermediate" \
        --use_default_pon_filtering=false \
        --make_examples_extra_args="$make_examples_extra_args"
}

run_clairs() {
    # Explicit prefixes keep the caller's real output paths and checks consistent.
    "$SINGULARITY_BIN" exec \
        --bind "$bind_paths" \
        "$SIF_PATH" \
        /opt/bin/run_clairs_to \
        --bed_fn "$regions_bed" \
        --tumor_bam_fn "$bam" \
        --ref_fn "$REFERENCE_FASTA" \
        --threads "$threads" \
        --platform hifi_revio \
        --sample_name "$sample" \
        --output_dir "$work_dir" \
        --snv_output_prefix "$sample.clairs" \
        --indel_output_prefix "$sample.clairs.indel" \
        --disable_nonsomatic_tagging \
        --haplotype_filtering_chunk_mode True \
        --disable_verdict \
        --snv_min_af 0 \
        --indel_min_af 0 \
        --conda_prefix /opt/micromamba/envs/clairs-to
}

run_longcalld() {
    local output_prefix="$work_dir/$sample.longcallD"
    local raw_vcf="$output_prefix.raw.vcf"
    local raw_vcf_gz="$raw_vcf.gz"
    local snv_indel_vcf_gz="$output_prefix.pass.snvs_indels.vcf.gz"

    "$LONGCALLD_BIN" call \
        -s --alt-cov 1 --som-alt 1 --som-mei-alt 1 \
        -n "$sample" \
        --hifi --region-file "$regions_bed" \
        -t "$threads" \
        -o "$raw_vcf" \
        -T "$MEI_REFERENCE" \
        "$REFERENCE_FASTA" \
        "$bam"

    # Preserve complete calls, then retain normalized PASS SNVs and indels.
    "$BCFTOOLS_BIN" view --threads "$threads" -Oz -o "$raw_vcf_gz" "$raw_vcf"
    "$BCFTOOLS_BIN" index --threads "$threads" --tbi "$raw_vcf_gz"
    rm -f -- "$raw_vcf"

    "$BCFTOOLS_BIN" view \
        --threads "$threads" \
        -v snps,indels \
        -i 'FILTER=="PASS" && INFO/SVTYPE="."' \
        -Ou "$raw_vcf_gz" |
        "$BCFTOOLS_BIN" norm \
            --threads "$threads" \
            --check-ref x -m -any --atomize \
            -f "$REFERENCE_FASTA" -Ou |
        "$BCFTOOLS_BIN" norm --threads "$threads" -d exact -Ou |
        "$BCFTOOLS_BIN" sort \
            --temp-dir "$work_dir/tmp/bcftools-sort.XXXXXX" \
            -Oz -o "$snv_indel_vcf_gz"
    "$BCFTOOLS_BIN" index --threads "$threads" --tbi "$snv_indel_vcf_gz"
}

# ---- 2. Independent >=2/3 consensus; PASS plus longcallD INFO/SOMATIC ----
caller_consensus() {
    for kind in SNV INDEL; do
        clairs="$SNV_OUT/calling/$reference/Clairs/$sample.clairs.vcf.gz"
        [[ "$kind" != INDEL ]] || clairs="$SNV_OUT/calling/$reference/Clairs/$sample.clairs.indel.vcf.gz"
        python3 "$SCRIPT_DIR/02.1_snv_filters.py" consensus \
            --reference "$reference" --kind "$kind" \
            --fasta "$REFERENCE_ROOT/$reference/genome.fa" \
            --vcfs "$clairs" \
                "$SNV_OUT/calling/$reference/DeepSomatic/$sample.deepsomatic.vcf.gz" \
                "$SNV_OUT/calling/$reference/longcallD/$sample.longcallD.pass.snvs_indels.vcf.gz" \
            --samples "$sample" "$sample" "$sample" \
            --output "$SNV_OUT/consensus/$reference.$kind.tsv"
    done
}

# ---- 3. Selected-reference assembly/HAL and population-AF filtering ----
snv_stage1_filtering() {
    for kind in SNV INDEL; do
        python3 "$SCRIPT_DIR/02.1_snv_filters.py" stage1 \
            --reference "$reference" --fasta "$REFERENCE_ROOT/$reference/genome.fa" \
            --consensus "$SNV_OUT/consensus/$reference.$kind.tsv" \
            --annotations "$EVIDENCE_ROOT/$reference/$kind.stage1_annotations.tsv" \
            --gnomad-af 0.0001 --output "$SNV_OUT/stage1/$reference.$kind.tsv"
    done
}

# ---- 4. HPRC ALT 31-mers, donor-DSA background and joint SNV+INDEL decisions ----
hprc_filtering() {
    "$CXX_BIN" -std=c++11 -O3 -pthread \
        -I"$JELLYFISH_INCLUDE" -L"$JELLYFISH_LIBDIR" -Wl,-rpath,"$JELLYFISH_LIBDIR" \
        "$SCRIPT_DIR/02.6_hprc_query.cpp" "$JELLYFISH_LIBRARY" \
        -o "$SNV_OUT/hprc/hprc-query"
    python3 "$SCRIPT_DIR/02.4_hprc_filters.py" \
        --reference "$reference" --donor "$donor" \
        --stage1 "$SNV_OUT/stage1/$reference.SNV.tsv" "$SNV_OUT/stage1/$reference.INDEL.tsv" \
        --fasta "$REFERENCE_ROOT/$reference/genome.fa" \
        --hprc-databases "$HPRC_DATABASES" --expected-haplotypes "$HPRC_EXPECT_DATABASES" \
        --dsa-db "$HPRC_DSA_DB" --jellyfish "$JELLYFISH_BIN" \
        --query-binary "$SNV_OUT/hprc/hprc-query" --threads "$THREADS" \
        --satellite-bed "$REFERENCE_ROOT/$reference/hprc_annotations/satellite.bed" \
        --segdup-bed "$REFERENCE_ROOT/$reference/hprc_annotations/segdup.bed" \
        --repeat-bed "$REFERENCE_ROOT/$reference/hprc_annotations/repeat.bed" \
        --control-fasta "$HPRC_CONTROL_FASTA" \
        --control-satellite-bed "$HPRC_CONTROL_BEDS/satellite.bed" \
        --control-segdup-bed "$HPRC_CONTROL_BEDS/segdup.bed" \
        --control-repeat-bed "$HPRC_CONTROL_BEDS/repeat.bed" \
        --controls "$HPRC_CONTROLS" --seed "$HPRC_SEED" --pseudocount "$HPRC_PSEUDOCOUNT" \
        --empirical-p "$HPRC_EMPIRICAL_P" --fdr "$HPRC_FDR" \
        --dsa-summary "$HPRC_DSA_ANCHOR/summary.json" \
        --dsa-tests "$HPRC_DSA_ANCHOR/joint_tests.tsv" \
        --output "$SNV_OUT/hprc/$reference/variants.tsv" \
        --audit "$SNV_OUT/hprc/$reference/audit.tsv"
}

# ---- 5. Reads in the HPRC output allele direction; recheck AF after a DSA flip ----
snv_read_filtering() {
    baseline="$EVIDENCE_ROOT/$reference/coverage_receipt.json"
    [[ "$reference" != DSA ]] || baseline="$EVIDENCE_ROOT/GRCh38/coverage_receipt.json"
    python3 "$SCRIPT_DIR/02.1_snv_filters.py" stage2 \
        --reference "$reference" --fasta "$REFERENCE_ROOT/$reference/genome.fa" \
        --input "$EVIDENCE_ROOT/$reference/read_evidence.tsv" --baseline "$baseline" \
        --stage1 "$SNV_OUT/stage1/$reference.SNV.tsv" "$SNV_OUT/stage1/$reference.INDEL.tsv" \
        --hprc "$SNV_OUT/hprc/$reference/variants.tsv" \
        --output "$SNV_OUT/stage2/$reference.filtered.tsv"
}

# ---- 6. GRCh38 Delly/Sniffles/Severus, followed by donor-level consolidation ----
sv_calling() {
    OUT="$SV_OUT"
    REFERENCE_FASTA="$REFERENCE_ROOT/GRCh38/genome.fa"
    while IFS=$'\t' read -r sample bam; do
        [[ "$sample" != sample ]] || continue
        call_delly
        call_sniffles
        call_severus
    done < "$SAMPLES"
}

call_delly() {
    delly lr -g "$REFERENCE_FASTA" -y pb -o "$OUT/delly/$sample/$sample.delly.bcf" "$bam"
    bcftools view -Oz -o "$OUT/delly/$sample/$sample.delly.vcf.gz" \
        "$OUT/delly/$sample/$sample.delly.bcf"
    tabix -p vcf "$OUT/delly/$sample/$sample.delly.vcf.gz"
}

# Sensitive mosaic Sniffles calling, retaining germline calls.
call_sniffles() {
    sniffles --input "$bam" --reference "$REFERENCE_FASTA" \
        --tandem-repeats "$TANDEM_REPEATS" --threads "$THREADS" \
        --vcf "$OUT/sniffles/$sample/$sample.sniffles.vcf.gz" \
        --allow-overwrite --minsvlen 50 --mosaic --mosaic-include-germline \
        --mosaic-af-min 0.001 --cluster-binsize 50 --cluster-merge-len 0.10 \
        --minsupport 1 --no-qc
    tabix -p vcf "$OUT/sniffles/$sample/$sample.sniffles.vcf.gz"
}

# Severus SV calling.
call_severus() {
    severus --target-bam "$bam" --out-dir "$OUT/severus/$sample" \
        --vntr-bed "$TANDEM_REPEATS" -t "$THREADS" --min-sv-size 50
}

# ---- 7. Preserve caller provenance and remove incomparable caller genotypes ----
consolidate_callsets() {
    local caller vcf annotated staged
    local -a staged_vcfs=()
    KANPIG_READS=()
    while IFS=$'\t' read -r sample bam; do
        [[ "$sample" != sample ]] || continue
        KANPIG_READS+=(--reads "$bam" --sample "$sample")
        for caller in delly sniffles severus; do
            vcf="$OUT/$caller/$sample/$sample.$caller.vcf.gz"
            [[ "$caller" != severus ]] || vcf="$OUT/severus/$sample/all_SVs/severus_all.vcf"
            annotated="$OUT/merged/input_vcfs/$sample.$caller.annotated.vcf.gz"
            staged="$OUT/merged/input_vcfs/$sample.$caller.vcf.gz"
            python3 "$SCRIPT_DIR/02.3_sv_filters.py" annotate \
                --input "$vcf" --output "$annotated" --caller "$caller" --sample "$sample"
            bcftools sort --max-mem 2G -Oz -o "$staged" "$annotated"
            bcftools index --tbi "$staged"
            staged_vcfs+=("$staged")
        done
    done < "$SAMPLES"
    bcftools merge --threads "$THREADS" --force-samples -F x -m none \
        --info-rules CALLERS:join,CALLER_COUNT:sum \
        -Oz -o "$OUT/merged/with_caller_genotypes.vcf.gz" "${staged_vcfs[@]}"
    bcftools view -G -Oz -o "$OUT/merged/01.merged.vcf.gz" \
        "$OUT/merged/with_caller_genotypes.vcf.gz"
    bcftools index --tbi "$OUT/merged/01.merged.vcf.gz"
}

# ---- 8. Kanpig mosaic support and Truvari collapse, as enabled in GTOP ----
genotype_and_collapse() {
    kanpig mosaic --input "$OUT/merged/01.merged.vcf.gz" --reference "$REFERENCE_FASTA" \
        --threads "$THREADS" "${KANPIG_READS[@]}" \
        --maxpaths 500 --neighdist 500 --bandwidth 5 --maxclust 5 --maxcoverage 2000 \
        --sizemin 40 --out "$OUT/merged/02.kanpig.unsorted.vcf"
    bcftools sort -Oz -o "$OUT/merged/02.kanpig.vcf.gz" "$OUT/merged/02.kanpig.unsorted.vcf"
    bcftools index --tbi "$OUT/merged/02.kanpig.vcf.gz"
    python3 "$SCRIPT_DIR/02.3_sv_filters.py" filter-support \
        --input "$OUT/merged/02.kanpig.vcf.gz" \
        --output "$OUT/merged/03.alt_support_ge2.vcf.gz" --min-alt-support 2
    bcftools index --tbi "$OUT/merged/03.alt_support_ge2.vcf.gz"
    local -a dynamic_threshold
    if truvari collapse -h 2>&1 | grep -q 'DYNTHRESH.*DYNTHRESH.*DYNTHRESH.*DYNTHRESH'; then
        dynamic_threshold=(--dynthresh 5 30 50 1500)
    else
        dynamic_threshold=(--dynthresh 5,30,50,1500)
    fi
    truvari collapse -i "$OUT/merged/03.alt_support_ge2.vcf.gz" \
        -o "$OUT/merged/04.collapsed.unsorted.vcf" -c "$OUT/merged/04.removed.unsorted.vcf" \
        --sizemin 40 "${dynamic_threshold[@]}" --keep maxqual
    python3 "$SCRIPT_DIR/02.3_sv_filters.py" consolidate \
        --kept "$OUT/merged/04.collapsed.unsorted.vcf" \
        --removed "$OUT/merged/04.removed.unsorted.vcf" \
        --output "$OUT/merged/04.collapsed.with_callers.vcf"
    bcftools sort -Oz -o "$OUT/merged/04.collapsed.vcf.gz" \
        "$OUT/merged/04.collapsed.with_callers.vcf"
    bcftools sort -Oz -o "$OUT/merged/04.removed.vcf.gz" "$OUT/merged/04.removed.unsorted.vcf"
    bcftools index --tbi "$OUT/merged/04.collapsed.vcf.gz"
    bcftools index --tbi "$OUT/merged/04.removed.vcf.gz"
}


# Output directories must be prepared before use. No scheduler/cache framework.
main "$@"
