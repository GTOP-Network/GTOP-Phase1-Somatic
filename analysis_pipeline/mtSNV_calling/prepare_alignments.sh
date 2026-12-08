#!/usr/bin/env bash
set -euo pipefail

GATK=/path/to/gatk-4.1.8.1/gatk
bam=/path/to/sample.bam
MT_REF=/path/to/standard/chrM.fasta
SHIFT_REF=/path/to/shifted/chrM.fasta
mkdir standard shifted tmp

# Extract mitochondrial reads and restore their original, unmapped representation.
"$GATK" PrintReads -I "$bam" -L chrM \
    --read-filter MateOnSameContigOrNoMappedMateReadFilter \
    --read-filter MateUnmappedAndUnmappedReadFilter -O tmp/subset.bam
"$GATK" RevertSam --INPUT tmp/subset.bam --OUTPUT tmp/unaligned.bam \
    --OUTPUT_BY_READGROUP false --VALIDATION_STRINGENCY LENIENT \
    --ATTRIBUTE_TO_CLEAR FT --ATTRIBUTE_TO_CLEAR CO --SORT_ORDER queryname \
    --RESTORE_ORIGINAL_QUALITIES false --SANITIZE false \
    --MAX_DISCARD_FRACTION 0.00001
"$GATK" SamToFastq --INPUT tmp/unaligned.bam --FASTQ tmp/interleaved.fastq \
    --INTERLEAVE true --NON_PF true

align_branch() {
    local branch=$1 ref=$2
    bwa mem -K 100000000 -p -v 3 -t 4 -Y \
        "$ref" tmp/interleaved.fastq > "$branch/aligned.sam"
    "$GATK" MergeBamAlignment --ALIGNED_BAM "$branch/aligned.sam" --UNMAPPED_BAM tmp/unaligned.bam \
        --OUTPUT "$branch/merged.bam" --REFERENCE_SEQUENCE "$ref" \
        --VALIDATION_STRINGENCY SILENT --EXPECTED_ORIENTATIONS FR \
        --ATTRIBUTES_TO_RETAIN X0 --ATTRIBUTES_TO_REMOVE NM --ATTRIBUTES_TO_REMOVE MD \
        --PAIRED_RUN true --SORT_ORDER unsorted --IS_BISULFITE_SEQUENCE false \
        --ALIGNED_READS_ONLY false --CLIP_ADAPTERS false --MAX_RECORDS_IN_RAM 2000000 \
        --ADD_MATE_CIGAR true --MAX_INSERTIONS_OR_DELETIONS -1 \
        --PRIMARY_ALIGNMENT_STRATEGY MostDistant --UNMAPPED_READ_STRATEGY COPY_TO_TAG \
        --ALIGNER_PROPER_PAIR_FLAGS true --UNMAP_CONTAMINANT_READS true --ADD_PG_TAG_TO_READS false
    "$GATK" MarkDuplicates --INPUT "$branch/merged.bam" --OUTPUT "$branch/marked.bam" \
        --METRICS_FILE "$branch/duplicate_metrics.txt" --VALIDATION_STRINGENCY SILENT \
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 --ASSUME_SORT_ORDER queryname \
        --CLEAR_DT false --ADD_PG_TAG_TO_READS false
    "$GATK" SortSam --INPUT "$branch/marked.bam" --OUTPUT "$branch/mt.bam" \
        --SORT_ORDER coordinate --CREATE_INDEX true --MAX_RECORDS_IN_RAM 300000
}

align_branch standard "$MT_REF"
align_branch shifted "$SHIFT_REF"
