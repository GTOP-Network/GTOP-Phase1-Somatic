#!/usr/bin/env python3
"""Create unique hg38 variants and variant/tissue pairs from mutation.csv."""
from pathlib import Path
import sys
import pandas as pd
import pysam

source, reference, output = sys.argv[1:]
d = pd.read_csv(source)
d = d[(d["sample"] != "BK161-0378") &
      d["mutation_origin_detail"].str.contains("share|hg38", na=False)].copy()
columns = ["hg38_chr", "hg38_pos", "hg38_ref", "hg38_alt"]
d = d.dropna(subset=columns)
d["hg38_chr"] = "chr" + d["hg38_chr"].astype(str).str.removeprefix("chr")
d["hg38_pos"] = d["hg38_pos"].astype(int)
for col in ["hg38_ref", "hg38_alt"]:
    d[col] = d[col].str.upper()
d = d.rename(columns=dict(zip(columns, ["chr", "pos", "ref", "alt"])))
d = d[d.ref.str.fullmatch("[ACGT]+") & d.alt.str.fullmatch("[ACGT]+") & d.ref.ne(d.alt)].copy()
with pysam.FastaFile(reference) as fasta:
    valid = [r.chr in fasta.references and r.pos >= 1 and
             fasta.fetch(r.chr, r.pos - 1, r.pos - 1 + len(r.ref)).upper() == r.ref
             for r in d.itertuples(index=False)]
d = d.loc[valid]
pairs = d[["chr", "pos", "ref", "alt", "tissue"]].drop_duplicates()
pairs.to_csv(f"{output}/variant_tissue.tsv", sep="\t", index=False)
variants = pairs[["chr", "pos", "ref", "alt"]].drop_duplicates()
variants.to_csv(f"{output}/variants.tsv", sep="\t", index=False)
variants[variants.ref.str.len().eq(1) & variants.alt.str.len().eq(1)].to_csv(
    f"{output}/motif_variants.tsv", sep="\t", index=False, header=False)
with open(f"{output}/variants.vcf", "w") as handle:
    handle.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for r in variants.itertuples(index=False):
        key = f"{r.chr}_{r.pos}_{r.ref}_{r.alt}"
        handle.write(f"{r.chr}\t{r.pos}\t{key}\t{r.ref}\t{r.alt}\t.\tPASS\t.\n")
