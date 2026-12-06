#!/usr/bin/env python3
"""RNA-seq gene-mask variant scores using the AlphaGenome v1 API."""
import os
import sys
import pandas as pd
from alphagenome.data import genome
from alphagenome.models import dna_client, variant_scorers

variants_file, ontology_file, output = sys.argv[1:]
# Mapping columns: tissue, ontology_curie. Preserve exact project tissue labels.
pairs = pd.read_csv(variants_file, sep="\t")
mapping = pd.read_csv(ontology_file, sep="\t")
client = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
scorer = variant_scorers.GeneMaskLFCScorer(requested_output=dna_client.OutputType.RNA_SEQ)
first = True
for r in pairs[["chr", "pos", "ref", "alt"]].drop_duplicates().itertuples(index=False):
    variant = genome.Variant(r.chr, int(r.pos), r.ref, r.alt)
    interval = genome.Interval(r.chr, int(r.pos) - 1, int(r.pos)).resize(2**20)
    scores = client.score_variant(interval=interval, variant=variant, variant_scorers=[scorer])
    table = variant_scorers.tidy_scores(scores, match_gene_strand=True)
    if table is None or table.empty:
        continue
    tissues = pairs.loc[pairs.chr.eq(r.chr) & pairs.pos.eq(r.pos) &
                        pairs.ref.eq(r.ref) & pairs.alt.eq(r.alt), ["tissue"]].drop_duplicates()
    selected_mapping = mapping.merge(tissues, on="tissue", validate="many_to_one")
    table = table.merge(selected_mapping, on="ontology_curie", how="inner")
    table = table.rename(columns={"tissue": "Tissue"})
    table["output_type"] = "RNA_SEQ"
    table["variant_id"] = f"{r.chr}:{r.pos}:{r.ref}>{r.alt}"
    table.to_csv(output, sep="\t", index=False, mode="w" if first else "a", header=first)
    first = False
if first:
    pd.DataFrame(columns=["variant_id", "gene_name", "quantile_score", "Tissue", "output_type"]).to_csv(
        output, sep="\t", index=False)
