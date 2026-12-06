#!/usr/bin/env python3
"""Query precomputed PromoterAI scores and retain transcript-level signed effects."""
import csv
import json
import math
import sys
import pysam

variants, reference, output = sys.argv[1:]
columns = ["chr", "pos", "ref", "alt", "promoterAI", "promoterAI_gene",
           "promoterAI_gene_id", "promoterAI_transcript_id", "promoterAI_n_annotations",
           "promoterAI_annotations"]
# The prepared BGZF reference has ten columns:
# chrom,pos,ref,alt,gene,gene_id,transcript_id,strand,tss_pos,promoterAI.
with pysam.TabixFile(reference) as table, open(output, "w") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    for row in csv.DictReader(open(variants), delimiter="\t"):
        chrom, pos, ref, alt = row["chr"], int(row["pos"]), row["ref"], row["alt"]
        matches = set()
        if chrom in table.contigs:
            for line in table.fetch(chrom, pos - 1, pos):
                f = line.split("\t")
                if (int(f[1]), f[2], f[3]) == (pos, ref, alt) and math.isfinite(float(f[9])):
                    matches.add(tuple(f[4:]))
        details = [dict(gene=f[0], gene_id=f[1], transcript_id=f[2], strand=f[3],
                        tss_pos=int(f[4]), promoterAI=float(f[5])) for f in sorted(matches)]
        best = max(details, key=lambda r: abs(r["promoterAI"])) if details else None
        writer.writerow([chrom, pos, ref, alt] +
            ([best["promoterAI"], best["gene"], best["gene_id"], best["transcript_id"],
              len(details), json.dumps(details, separators=(",", ":"))] if best else [".", ".", ".", ".", 0, "."]))
