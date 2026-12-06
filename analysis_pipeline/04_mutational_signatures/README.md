# 04 - Mutational signatures

Characterise the mutational processes active in each tissue by extracting SBS and ID signatures and comparing their composition across tissues and donors.

## Inputs

- High-confidence somatic calls from stage 02.
- Reference genome for trinucleotide context extraction.
- Reference signature catalogue used for matching.
- Sample metadata, including donor age where available.

## Workflow

1. Build SBS and ID count matrices for each sample, tissue and donor.
2. Extract de novo signatures with the selected tool and match them to the reference catalogue.
3. Compare signature exposures across tissues and donors, and test for tissue-specific enrichment.
4. Relate exposures to donor-level covariates such as age.

## Expected outputs

- `matrices/` - per-sample SBS and ID matrices.
- `signatures/exposures.tsv` - extracted signature exposures.
- `signatures/similarity.tsv` - cosine similarity to catalogue signatures.
- `tissue_comparison/` - enrichment statistics and the data behind the signature figures.

## Status

```
Status:   scaffold
Entry:    scripts/04_mutational_signatures.R (to be added)
Owner:    GTOP-Network
```

Configuration is read from `config.sh`; start from `config.example.sh`. See [../README.md](../README.md) for stage-level documentation and [../ANALYSIS_PIPELINE.md](../ANALYSIS_PIPELINE.md) for shared conventions.
