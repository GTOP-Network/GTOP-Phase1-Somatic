#!/usr/bin/env python3
import sys
import pysam
from nucflag.classifier.classifier import classify_plot_assembly
from nucflag.config import DEF_CONFIG

out = sys.argv[1]
with pysam.AlignmentFile(f"{out}/diploid.corrected.bam") as bam:
    contigs = list(zip(bam.references, bam.lengths))
with open(f"{out}/nucflag.bed", "w") as output:
    for chrom, length in contigs:
        for start in range(0, length, 5_000_000):
            calls = classify_plot_assembly(
                f"{out}/diploid.corrected.bam", None, None, None,
                1, chrom, start, min(start + 5_000_000, length),
                DEF_CONFIG, None, set(), set(), 100,
            )
            output.write(calls.write_csv(include_header=False, separator="\t"))
