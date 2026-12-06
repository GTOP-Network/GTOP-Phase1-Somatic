# 03 - Clonal architecture

Convert read-level evidence into corrected variant allele fractions, infer the clonal composition of each tissue sample and reconstruct per-donor clone trees.

## Inputs

- Annotated somatic calls and the evidence table from stage 02.
- Per-sample purity and local copy-number estimates.
- Coverage summaries from stage 00.

## Workflow

1. Correct read counts for local copy number and sample purity.
2. Fit mixture models to the per-sample VAF distribution and assign calls to candidate clones.
3. Check clone assignments against the VAF ordering implied by shared and private variants.
4. Reconstruct per-donor clone trees and compare clone structure across tissues.

## Expected outputs

- `vaf/<sample>.vaf.tsv` - corrected VAFs and clone assignments.
- `clones/<donor>.clone_tree.json` - machine-readable clone trees.
- `clone_summary.tsv` - clone-level statistics per donor and tissue.
- `diagnostics/` - VAF histograms and model-fit plots.

## Notes

Tree topology must be reproducible from the recorded assignments; the stage writes both the tree and the evidence it was derived from.

## Status

```
Status:   scaffold
Entry:    scripts/03_clonal_architecture.R (to be added)
Owner:    GTOP-Network
```

Configuration is read from `config.sh`; start from `config.example.sh`. See [../README.md](../README.md) for stage-level documentation and [../ANALYSIS_PIPELINE.md](../ANALYSIS_PIPELINE.md) for shared conventions.
