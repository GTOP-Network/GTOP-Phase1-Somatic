# Tissue-Shared Variant Analysis

Classifies tissue-shared variants as blood-derived or early developmental using Beta mixture model and phylogenetic EM.

## Function

### `run_phylo_em_blood_origin()`

**Input:**
- `variant_df`: donor, var_id, tissue, subtissue, VAF, DP
- `blood_vaf_df`: donor, var_id, vaf_blood
- `p_inf_high`: cutoff (default 0.5)
- `likelihood_temperature`: default 1

**Output:**
- `variant_df`: with `p_blood_derived` posterior probability
- `variant_classification`: origin_status per variant
- `diagnostics`: EM convergence

### `classify_variant_origins()`

Classifies variants into:
- **"blood-derived"**: posterior > cutoff
- **"early development"**: posterior ≤ cutoff
- **"unresolved"**: no blood sample or discordant posteriors

## Usage

```r
source("tissue_shared/blood_origin_functions.R")

result <- run_phylo_em_blood_origin(
  variant_df = variants,
  blood_vaf_df = blood_vaf
)
```
