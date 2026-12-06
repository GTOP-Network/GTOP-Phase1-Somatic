#!/usr/bin/env bash
# Usage: bash mtSNV/prepare_alignments.sh INPUT.bam OUTPUT_DIR
set -euo pipefail

bam=$(realpath -se "${1:?Specify an indexed GRCh38 WGS BAM}")
dest=${2:?Specify a directory for the standard and shifted alignments}
standard=$(realpath "${MT_REF:?Specify the standard chrM FASTA}")
shifted=$(realpath "${SHIFT_REF:?Specify the shifted chrM FASTA}")
mkdir -p "$dest"
cd "$dest"
mkdir standard shifted tmp

run_gatk() {
    "${GATK_CALL:-gatk}" --java-options "-Xmx${JAVA_MEM:-8g} -Djava.io.tmpdir=./tmp" "$@"
}

# Extract mitochondrial reads and restore their original, unmapped representation.
run_gatk PrintReads -I "$bam" -L chrM \
    --read-filter MateOnSameContigOrNoMappedMateReadFilter \
    --read-filter MateUnmappedAndUnmappedReadFilter -O tmp/subset.bam
run_gatk RevertSam --INPUT tmp/subset.bam --OUTPUT tmp/unaligned.bam \
    --OUTPUT_BY_READGROUP false --VALIDATION_STRINGENCY LENIENT \
    --ATTRIBUTE_TO_CLEAR FT --ATTRIBUTE_TO_CLEAR CO --SORT_ORDER queryname \
    --RESTORE_ORIGINAL_QUALITIES false --SANITIZE "${MT_SANITIZE:-false}" \
    --MAX_DISCARD_FRACTION 0.00001
run_gatk SamToFastq --INPUT tmp/unaligned.bam --FASTQ tmp/interleaved.fastq \
    --INTERLEAVE true --NON_PF true

align_branch() {
    local branch=$1 ref=$2
    "${BWA:-bwa}" mem -K 100000000 -p -v 3 -t "${THREADS:-4}" -Y \
        "$ref" tmp/interleaved.fastq > tmp/aligned.sam
    run_gatk MergeBamAlignment --ALIGNED_BAM tmp/aligned.sam --UNMAPPED_BAM tmp/unaligned.bam \
        --OUTPUT tmp/merged.bam --REFERENCE_SEQUENCE "$ref" \
        --VALIDATION_STRINGENCY SILENT --EXPECTED_ORIENTATIONS FR \
        --ATTRIBUTES_TO_RETAIN X0 --ATTRIBUTES_TO_REMOVE NM --ATTRIBUTES_TO_REMOVE MD \
        --PAIRED_RUN true --SORT_ORDER unsorted --IS_BISULFITE_SEQUENCE false \
        --ALIGNED_READS_ONLY false --CLIP_ADAPTERS false --MAX_RECORDS_IN_RAM 2000000 \
        --ADD_MATE_CIGAR true --MAX_INSERTIONS_OR_DELETIONS -1 \
        --PRIMARY_ALIGNMENT_STRATEGY MostDistant --UNMAPPED_READ_STRATEGY COPY_TO_TAG \
        --ALIGNER_PROPER_PAIR_FLAGS true --UNMAP_CONTAMINANT_READS true --ADD_PG_TAG_TO_READS false
    run_gatk MarkDuplicates --INPUT tmp/merged.bam --OUTPUT tmp/marked.bam \
        --METRICS_FILE "$branch/duplicate_metrics.txt" --VALIDATION_STRINGENCY SILENT \
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 --ASSUME_SORT_ORDER queryname \
        --CLEAR_DT false --ADD_PG_TAG_TO_READS false
    run_gatk SortSam --INPUT tmp/marked.bam --OUTPUT "$branch/mt.bam" \
        --SORT_ORDER coordinate --CREATE_INDEX true --MAX_RECORDS_IN_RAM 300000
    rm -- tmp/aligned.sam tmp/merged.bam tmp/marked.bam
}

align_branch standard "$standard"
align_branch shifted "$shifted"
rm -- tmp/subset.bam tmp/unaligned.bam tmp/interleaved.fastq
