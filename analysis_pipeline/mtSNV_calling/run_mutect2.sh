#!/usr/bin/env bash
set -euo pipefail

GATK=/path/to/gatk-4.1.8.1/gatk
FILTER=/path/to/gatk-4.1.7.0/gatk
MT_REF=/path/to/standard/chrM.fasta
SHIFT_REF=/path/to/shifted/chrM.fasta
CHAIN=/path/to/ShiftBack.chain

call_region() {
    "$GATK" Mutect2 -I "$1.bam" -R "$2" -L "$3" \
        --mitochondria-mode --max-reads-per-alignment-start 75 --max-mnp-distance 0 \
        --read-filter MateOnSameContigOrNoMappedMateReadFilter \
        --read-filter MateUnmappedAndUnmappedReadFilter \
        --annotation StrandBiasBySample -O "$1.vcf.gz"
}

call_region standard "$MT_REF" chrM:576-16024
call_region shifted "$SHIFT_REF" chrM:8025-9144

"$GATK" LiftoverVcf --INPUT shifted.vcf.gz --OUTPUT lifted.vcf.gz \
    --REFERENCE_SEQUENCE "$MT_REF" --CHAIN "$CHAIN" --REJECT rejected.vcf.gz
"$GATK" MergeVcfs --INPUT standard.vcf.gz --INPUT lifted.vcf.gz --OUTPUT merged.vcf.gz
"$GATK" MergeMutectStats --stats standard.vcf.gz.stats --stats shifted.vcf.gz.stats -O merged.vcf.gz.stats
"$FILTER" FilterMutectCalls -R "$MT_REF" -V merged.vcf.gz --stats merged.vcf.gz.stats \
    --mitochondria-mode --max-alt-allele-count 4 --min-allele-fraction 0 \
    --contamination-estimate 0 -O filtered.vcf.gz

printf 'chrM\t3106\t3107\n' > gap.bed
"$FILTER" IndexFeatureFile -I gap.bed
"$FILTER" VariantFiltration -R "$MT_REF" -V filtered.vcf.gz --apply-allele-specific-filters \
    --mask gap.bed --mask-name blacklisted_site -O final.vcf.gz
