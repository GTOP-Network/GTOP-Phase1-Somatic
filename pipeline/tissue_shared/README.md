# Tissue-shared variant analysis

This base R script estimates the probability of a blood-derived contribution
for each solid-tissue record of a shared variant.

Run this example from the `tissue_shared` directory. The synthetic data contain
36 solid-tissue observations and 10 matched blood VAFs across three donors.

```r
source("blood_origin_functions.R")

variants <- read.csv("example_data/variant_df.csv")
blood_vaf <- read.csv("example_data/blood_vaf_df.csv")

result <- run_phylo_em_blood_origin(variants, blood_vaf)
result$variant_df
```

Inputs:

- `variant_df`: `donor`, `var_id`, `tissue`, and `VAF` for variants already
  selected as tissue-shared. Rows labelled `Whole_Blood` are excluded.
- `blood_vaf_df`: `donor`, `var_id`, and `vaf_blood`, with at most one row
  per donor and variant. Use fractions from 0 to 1 for both VAF columns.

Outputs:

- `result$variant_df`: solid-tissue rows with matched `vaf_blood`, posterior
  `p_blood_derived`, and `origin_call`: `blood-derived` for p ≥ 0.5,
  `below threshold` for p < 0.5, or `unresolved` with an `NA` posterior
  when there is no usable positive blood VAF.
- `result$mix_params`: final model parameters.
- `result$diagnostics`: maximum posterior change at each iteration.
