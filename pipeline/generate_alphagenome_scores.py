#!/usr/bin/env python3
# Input: hg38 chrom, 1-based pos, ref, alt; ontology_curies contains the target tissue IDs.
import os
from alphagenome.data import genome
from alphagenome.models import dna_client, variant_scorers

# AlphaGenome v1: https://www.alphagenomedocs.com/colabs/v1/quick_start.html

# ---- 1. Variant and 1-Mb genomic interval ----
client = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
variant = genome.Variant(chrom, int(pos), ref, alt)
interval = genome.Interval(chrom, int(pos) - 1, int(pos)).resize(2**20)

# ---- 2. RNA-seq gene-mask effects ----
scorer = variant_scorers.GeneMaskLFCScorer(
    requested_output=dna_client.OutputType.RNA_SEQ
)
scores = client.score_variant(
    interval=interval,
    variant=variant,
    variant_scorers=[scorer],
)

# ---- 3. Target tissue scores ----
table = variant_scorers.tidy_scores(scores, match_gene_strand=True)
tissue_scores = table[table["ontology_curie"].isin(ontology_curies)]
