#!/usr/bin/env bash
# Genome assembly and assessment. Replace /path/to paths before use.
# Software: hifiasm 0.25.0-r726; Verkko 2.3.2.
# Software: minimap2 2.30; samtools 1.23; Inspector 1.3.1; NucFlag 0.3.8.
set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# ---- 0. Inputs, references and parameters ----
HIFI=/path/to/input/sample.hifi.fastq.gz
ONT=/path/to/input/sample.ont_ul.fastq.gz
HIC1=/path/to/input/sample.hic.R1.fastq.gz
HIC2=/path/to/input/sample.hic.R2.fastq.gz
OUT=/path/to/output/01_assembly
HG38=/path/to/reference/hg38/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta
CHM13=/path/to/reference/chm13/chm13v2.0.fa
LINEAGE_LIBRARY=/path/to/reference/compleasm
FLAGGER_ALPHA=/path/to/software/hmm_flagger/alpha.tsv
ASSEMBLY_METHOD=verkko  # verkko or hifiasm; select one assembly strategy.
THREADS=48

# Public reference downloads (the sample's diploid assembly is project generated):
# GRCh38, Broad analysis set:
# https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta
# CHM13 v2.0:
# https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chm13v2.0.fa.gz
# primates_odb12: https://busco-data.ezlab.org/v5/data/lineages/
# Use the same primates_odb12 release across samples.
# compleasm can download the lineage: compleasm download primates_odb12 --odb odb12 -L "$LINEAGE_LIBRARY"
# HMM-Flagger alpha.tsv is a software configuration, not a genome reference:
# https://github.com/mobinasri/flagger

main() {
    case "$ASSEMBLY_METHOD" in
        hifiasm)
            hifiasm_assembly
            inspector_correction
            ;;
        verkko) verkko_assembly ;;
    esac
    assembly_statistics
    completeness_assessment
    inspector_assessment
    diploid_read_alignment
    nucflag_assessment
    hmm_flagger_assessment
}

# ---- 1. HiFi-only diploid assembly ----
function hifiasm_assembly() {
    hifiasm -o "$OUT/sample.asm" -t "$THREADS" "$HIFI"
    awk '$1 == "S" {print ">" $2 "\n" $3}' \
        "$OUT/sample.asm.bp.hap1.p_ctg.gfa" > "$OUT/hap1.raw.fa"
    awk '$1 == "S" {print ">" $2 "\n" $3}' \
        "$OUT/sample.asm.bp.hap2.p_ctg.gfa" > "$OUT/hap2.raw.fa"
}

# ---- 1.1. Inspector assessment and small-error correction of hifiasm contigs ----
function inspector_correction() {
    for hap in hap1 hap2; do
        inspector.py -c "$OUT/$hap.raw.fa" -r "$HIFI" \
            --datatype hifi -t "$THREADS" -o "$OUT/inspector/$hap.raw/"
        inspector-correct.py -i "$OUT/inspector/$hap.raw/" \
            --datatype pacbio-hifi --skip_structural -t "$THREADS" \
            -o "$OUT/inspector/$hap.corrected/"
        cp "$OUT/inspector/$hap.corrected/contig_corrected.fa" "$OUT/$hap.fa"
    done
}

# ---- 2. HiFi + ultra-long ONT + Hi-C assembly ----
function verkko_assembly() {
    verkko -d "$OUT/verkko" \
        --hifi "$HIFI" --nano "$ONT" --hic1 "$HIC1" --hic2 "$HIC2" \
        --unitig-abundance 4 --screen-human-contaminants \
        --local --local-cpus 80 --local-memory 800
}

# ---- 3. Contiguity and reference-based assessment ----
function assembly_statistics() {
    for hap in hap1 hap2; do
        for reference in hg38 chm13; do
            ref="$HG38"
            [[ "$reference" != chm13 ]] || ref="$CHM13"
            quast-lg.py "$OUT/$hap.fa" -r "$ref" \
                --large --est-ref-size 3100000000 --no-icarus \
                -t 32 -o "$OUT/quast/$hap.$reference"
        done
    done
}

# ---- 4. Conserved single-copy gene completeness ----
function completeness_assessment() {
    for hap in hap1 hap2; do
        compleasm run -a "$OUT/$hap.fa" -o "$OUT/compleasm/$hap" \
            -l primates_odb12 --odb odb12 -L "$LINEAGE_LIBRARY" -t 32
    done
}

# ---- 5. Assess final haplotypes, including post-correction hifiasm assemblies ----
function inspector_assessment() {
    for hap in hap1 hap2; do
        inspector.py -c "$OUT/$hap.fa" -r "$HIFI" \
            --datatype hifi -t 64 -o "$OUT/inspector/$hap"
    done
}

# ---- 6. Joint diploid alignment and secphase correction ----
function diploid_read_alignment() {
    # Prefix contigs to keep the two haplotypes distinct in a joint reference.
    sed 's/^>/>hap1_/' "$OUT/hap1.fa" > "$OUT/diploid.fa"
    sed 's/^>/>hap2_/' "$OUT/hap2.fa" >> "$OUT/diploid.fa"
    samtools faidx "$OUT/diploid.fa"
    minimap2 -ax map-hifi --eqx --MD -t 28 "$OUT/diploid.fa" "$HIFI" \
        | samtools sort -@ 2 -o "$OUT/diploid.aligned.bam"
    correct_bam --inputBam "$OUT/diploid.aligned.bam" --outputBam /dev/stdout \
        --primaryOnly --minReadLen 5000 --minAlignmentLen 5000 --maxDiv 0.1 --threads 2 \
        | samtools calmd -b -@ 2 - "$OUT/diploid.fa" > "$OUT/diploid.corrected.bam"
    samtools index "$OUT/diploid.corrected.bam"
}

# ---- 7. NucFlag: original default configuration, independent 5-Mb windows ----
function nucflag_assessment() {
    python3 "$SCRIPT_DIR/01.1_nucflag_assessment.py" "$OUT"
}

# ---- 8. HMM-Flagger coverage states and self-homology alignment ----
function hmm_flagger_assessment() {
    awk 'BEGIN {OFS="\t"} {print $1, 0, $2}' \
        "$OUT/diploid.fa.fai" > "$OUT/whole_genome.bed"
    printf '{"whole_genome":"%s/whole_genome.bed"}\n' "$OUT" > "$OUT/annotations.json"
    bam2cov --bam "$OUT/diploid.corrected.bam" \
        --output "$OUT/coverage.cov.gz" --annotationJson "$OUT/annotations.json" \
        --threads 16 --baselineAnnotation whole_genome
    hmm_flagger --input "$OUT/coverage.cov.gz" --outputDir "$OUT/hmm_flagger" \
        --alphaTsv "$FLAGGER_ALPHA" --labelNames Err,Dup,Hap,Col --threads 16
    minimap2 -k 19 -a -x asm5 -D -I8g -t 10 "$OUT/diploid.fa" "$OUT/diploid.fa" \
        | samtools sort -@ 2 -m 1G -o "$OUT/self_homology.bam"
    samtools index "$OUT/self_homology.bam"
    python3 /path/to/software/hmm_flagger/src/filter_hmm_flagger_calls.py \
        --inputBam "$OUT/self_homology.bam" \
        --inputBed "$OUT/hmm_flagger/final_flagger_prediction.bed" \
        --outputBed "$OUT/hmm_flagger/final_flagger_prediction.conservative.bed" --threads 16
}

main "$@"
