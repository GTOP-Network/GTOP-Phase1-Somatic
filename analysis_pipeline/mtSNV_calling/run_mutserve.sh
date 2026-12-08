#!/usr/bin/env bash
set -euo pipefail

MUTSERVE_JAR=/path/to/mutserve-2.0.3.jar
MT_REF=/path/to/chrM.fasta
BAM=mutserve.bam

java -jar "$MUTSERVE_JAR" call \
    --reference "$MT_REF" --contig-name chrM \
    --level 0 --baseQ 25 --mapQ 25 --threads 1 \
    --write-raw --output calls.vcf.gz "$BAM"
