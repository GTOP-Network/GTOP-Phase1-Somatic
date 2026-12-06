# 05 - Somatic xQTL

Test whether somatic variants are associated with gene and transcript expression phenotypes in the same tissue, using the GTOP expression and genotype resources.

## Inputs

- Somatic calls and clone assignments from stage 03.
- Gene- and transcript-level expression phenotypes from the GTOP pipelines.
- Matched germline genotypes and covariates used by the GTOP QTL analyses.

## Workflow

1. Encode somatic status per gene and sample and align it with expression phenotypes, genotypes and covariates.
2. Fit the association model documented in this README and apply the project-wide multiple-testing correction.
3. Report effect sizes with confidence intervals and retain candidate genes for integration.

## Expected outputs

- `input/` - association-ready phenotype, genotype and covariate tables.
- `results/associations.tsv` - summary statistics for every tested pair.
- `results/significant.tsv` - candidate genes passing the correction threshold.
- `qc/sample_overlap.tsv` - samples retained in the model.

## Notes

The model specification (covariates, transformation, correction) is fixed before the analysis and recorded in this README and in the run metadata.

## Status

```
Status:   scaffold
Entry:    scripts/05_somatic_xqtl.sh (to be added)
Owner:    GTOP-Network
```

Configuration is read from `config.sh`; start from `config.example.sh`. See [../README.md](../README.md) for stage-level documentation and [../ANALYSIS_PIPELINE.md](../ANALYSIS_PIPELINE.md) for shared conventions.
