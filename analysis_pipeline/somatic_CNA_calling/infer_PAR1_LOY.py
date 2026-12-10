#!/usr/bin/env python3
# blocks: donor/sample/phase_set/hap1/hap2 bias-corrected PAR1 counts; sample_index: all male donor/sample pairs.
from collections import defaultdict
from math import nan

# ---- 1. Pool all assayed tissues within donor and phase set ----
pooled = defaultdict(lambda: [0.0, 0.0])
for block in blocks:
    phase_key = (block["donor"], block["phase_set"])
    pooled[phase_key][0] += block["hap1"]
    pooled[phase_key][1] += block["hap2"]

# ---- 2. Assign the lower-depth haplotype to Y ----
y_haplotype = {}
for phase_key, (hap1, hap2) in pooled.items():
    if hap1 == hap2:
        y_haplotype[phase_key] = None
    elif hap1 < hap2:
        y_haplotype[phase_key] = 0
    else:
        y_haplotype[phase_key] = 1

# ---- 3. Sum X/Y counts for each tissue and estimate LOY ----
counts = defaultdict(lambda: [0.0, 0.0])
ambiguous = set()
for block in blocks:
    sample_key = (block["donor"], block["sample"])
    phase_key = (block["donor"], block["phase_set"])
    y_index = y_haplotype[phase_key]
    if y_index is None:
        ambiguous.add(sample_key)
        continue

    haplotypes = [block["hap1"], block["hap2"]]
    counts[sample_key][0] += haplotypes[1 - y_index]
    counts[sample_key][1] += haplotypes[y_index]

LOY_fraction = {}
for sample_key in sample_index:
    x_depth, y_depth = counts[sample_key]
    if x_depth > 0 and sample_key not in ambiguous:
        LOY_fraction[sample_key] = 1 - y_depth / x_depth
    else:
        LOY_fraction[sample_key] = nan
