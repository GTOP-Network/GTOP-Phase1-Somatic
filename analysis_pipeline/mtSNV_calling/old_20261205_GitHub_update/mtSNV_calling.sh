#!/usr/bin/env bash
# Somatic mtDNA SNVs from matched tissues. Usage: bash mtSNV_calling.sh samples.tsv results
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: bash mtSNV_calling.sh samples.tsv results" >&2; exit 2; }
manifest=$1
out=$(realpath -m "$2")
helpers=$(cd "$(dirname "${BASH_SOURCE[0]}")/mtSNV" && pwd)
python=${PYTHON:-python3}
numt_sites=$(realpath -e "${NUMT_SITES:-$HOME/.cache/mtSNV/NUMT_FP.txt}")
: "${GATK_CALL:?Set the GATK 4.1.8.1 launcher}" "${GATK_FILTER:?Set the GATK 4.1.7.0 launcher}"
MT_REF=$(realpath -e "${MT_REF:?Standard chrM FASTA}")
SHIFT_REF=$(realpath -e "${SHIFT_REF:?Shifted chrM FASTA}")
chain=$(realpath -e "${SHIFT_CHAIN:?ShiftBack.chain}")
ms_ref=$(realpath -e "${MUTSERVE_REF:-$(dirname "$MT_REF")/chrM.fasta}")
jar=$(realpath -e "${MUTSERVE_JAR:?Mutserve 2.0.3 JAR}")
export MT_REF SHIFT_REF THREADS=${THREADS:-4}

gatk_call()   { "$GATK_CALL"   --java-options "-Xmx8g -Djava.io.tmpdir=$work/tmp" "$@"; }
gatk_filter() { "$GATK_FILTER" --java-options "-Xmx2500m -Djava.io.tmpdir=$work/tmp" "$@"; }

call_region() {
    local branch=$1 reference=$2 interval=$3
    gatk_call Mutect2 -R "$reference" -I "$clean/$branch.bam" -L "$interval" \
        --read-filter MateOnSameContigOrNoMappedMateReadFilter \
        --read-filter MateUnmappedAndUnmappedReadFilter --annotation StrandBiasBySample \
        --mitochondria-mode true --max-reads-per-alignment-start 75 --max-mnp-distance 0 \
        --native-pair-hmm-threads "$THREADS" -O "$work/$branch.vcf.gz"
}

call_sample() (
    sample=$1
    wgs=$(realpath -se "$2")
    ms_wgs=$wgs
    if [[ -n ${MUTSERVE_WGS_DIR:-} ]]; then ms_wgs=$(realpath -se "$MUTSERVE_WGS_DIR/$sample.bam"); fi
    [[ $sample =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || { echo "Invalid sample ID: $sample" >&2; exit 1; }
    target="$out/samples/$sample"
    [[ ! -e "$target" ]] || { echo "Output already exists: $target" >&2; exit 1; }
    work=$(mktemp -d "$out/samples/.$sample.XXXXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    clean="$work/clean"; m2="$work/result/mutect2"
    mkdir -p "$work/tmp" "$m2" "$work/result/mutserve/call" "$work/ms-input"

    # Trace nuclear mates and nuclear split alignments in WGS, then remove those fragments from both inputs.
    if [[ -n ${MT_ALIGNMENTS_DIR:-} ]]; then
        aligned="$MT_ALIGNMENTS_DIR/$sample"
    else
        aligned="$work/aligned"
        bash "$helpers/prepare_alignments.sh" "$wgs" "$aligned"
    fi
    "$python" "$helpers/fragment_filter.py" --wgs "$wgs" --mutserve-wgs "$ms_wgs" \
        --standard "$aligned/standard/mt.bam" --shifted "$aligned/shifted/mt.bam" --out "$clean"
    mv "$clean/discovery.tsv" "$clean/counts.tsv" "$work/result/"

    # Mutect2: call the two intervals and lift the control-region calls back to standard coordinates.
    call_region standard "$MT_REF" chrM:576-16024
    call_region shifted "$SHIFT_REF" chrM:8025-9144
    gatk_call LiftoverVcf --INPUT "$work/shifted.vcf.gz" --OUTPUT "$work/lifted.vcf.gz" \
        --REFERENCE_SEQUENCE "$MT_REF" --CHAIN "$chain" --REJECT "$m2/liftover_rejected.vcf.gz"
    raw="$m2/merged.raw.vcf.gz"
    gatk_call MergeVcfs --INPUT "$work/standard.vcf.gz" --INPUT "$work/lifted.vcf.gz" --OUTPUT "$raw"
    gatk_call MergeMutectStats --stats "$work/standard.vcf.gz.stats" --stats "$work/shifted.vcf.gz.stats" -O "$raw.stats"
    gatk_filter FilterMutectCalls -R "$MT_REF" -V "$raw" --stats "$raw.stats" --mitochondria-mode \
        --max-alt-allele-count 4 --min-allele-fraction 0 --contamination-estimate 0 \
        --filtering-stats "$m2/filtering.stats" -O "$work/filtered.vcf.gz"
    printf 'chrM\t3106\t3107\n' > "$work/gap.bed"
    gatk_filter IndexFeatureFile -I "$work/gap.bed"
    gatk_filter VariantFiltration -R "$MT_REF" -V "$work/filtered.vcf.gz" --apply-allele-specific-filters \
        --mask "$work/gap.bed" --mask-name blacklisted_site -O "$m2/$sample.final.vcf.gz"

    # Mutserve: call the retained original chrM alignments and keep allele-specific raw support.
    ln -s "$clean/wgs.bam" "$work/ms-input/$sample.bam"
    ln -s "$clean/wgs.bam.bai" "$work/ms-input/$sample.bam.bai"
    (
        cd "$work/result/mutserve/call"
        "${JAVA:-java}" -Xmx3g -XX:ParallelGCThreads=1 -XX:ConcGCThreads=1 \
            -Djava.io.tmpdir="$work/tmp" -jar "$jar" call --reference "$ms_ref" --contig-name chrM \
            --level 0 --baseQ 25 --mapQ 25 --threads 1 --write-raw --no-ansi \
            --output calls.vcf.gz "$work/ms-input/$sample.bam"
        [[ -s calls.txt && -s calls_raw.txt && -s calls.vcf.gz ]]
        [[ -s calls.vcf.gz.tbi ]] || "${BCFTOOLS:-bcftools}" index -t calls.vcf.gz
    )
    mv -T -- "$work/result" "$target"
)

mkdir -p "$out/samples"
exec 3< "$manifest"
IFS= read -r header <&3
[[ ${header%$'\r'} == $'sample\tdonor\ttissue\thaplocheck_qc\tbam' ]] || { echo "Unexpected manifest header" >&2; exit 1; }
while IFS=$'\t' read -r sample donor tissue haplocheck bam <&3 || [[ -n $sample ]]; do
    call_sample "$sample" "${bam%$'\r'}"
    "$python" "$helpers/consensus.py" "$sample" "$out" --reference "$MT_REF"
done
exec 3<&-

# Assess tissue sharing from full dual-PASS evidence. Retain subset-of-tissue SNVs after
# sample/site, read-position and strand QC, requiring 0.005 < VAF < 0.95 and ALT depth >=3 in each caller.
"$python" "$helpers/somatic.py" --samples "$manifest" --run-dir "$out" --numt-sites "$numt_sites"
