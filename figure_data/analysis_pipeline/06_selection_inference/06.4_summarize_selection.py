#!/usr/bin/env python3
import sys
import numpy as np
import pandas as pd

out = sys.argv[1]
meta = pd.read_csv(f"{out}/sample_metadata.tsv", sep="\t")
rows = []
for m in meta.itertuples(index=False):
    p = pd.read_csv(f"{out}/{m.sample}.posterior.csv")
    age = m.age_years * 365
    population, rate = 10 ** p.par_N, 10 ** p.par_lambda_ss
    time = p.par_t_s * (age - np.log(0.001 * population) / rate)
    remaining = age - time
    minimum_s = np.maximum(0, (rate * remaining - np.log(population)) / (rate * remaining))
    maximum_s = (rate * remaining - np.log(0.001 * population)) / (rate * remaining)
    absolute_s = minimum_s + p.par_s * (maximum_s - minimum_s)
    size = np.minimum(1, np.exp(rate * (1 - absolute_s) * remaining) / population)
    size = size[np.isfinite(size) & (size >= 0)]
    # Match the active summarizer: fraction of final-population particles.
    probability = float(np.mean(size >= 0.04)) if len(size) else np.nan
    mobster = pd.read_csv(f"{out}/{m.sample}.mobster.tsv", sep="\t").iloc[0]
    available = mobster['status'] == 'complete' and pd.notna(mobster['selected_K'])
    supported = available and mobster['selected_K'] >= 1
    rows.append(dict(sample=m.sample, donor=m.donor, tissue=m.tissue,
        selection_probability=probability, SCIFER_selection=probability >= 0.75,
        mobster_available=available, mobster_supported=supported,
        selection_group='Selection' if probability >= 0.75 and supported else 'Other'))
pd.DataFrame(rows).to_csv(f"{out}/sample_selection.tsv", sep="\t", index=False)
