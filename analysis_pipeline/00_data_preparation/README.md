# 00 - Data preparation

Assemble the analysis-ready inputs for every downstream stage: a validated sample sheet, harmonised alignments, matched tissue/normal pairs and coverage summaries.

## Inputs

- Donor, tissue and specimen metadata exported from the GTOP sample tracking system.
- Per-library BAM/CRAM alignments and their indexes.
- Reference genome FASTA and index; callable-region BED.
- Library QC metrics produced by the sequencing facility.

## Workflow

1. Build the sample sheet from the metadata export and validate identifiers, assay type and file paths.
2. Check read groups, reference contigs and mapping statistics of every alignment; rewrite read groups where needed.
3. Compute coverage over the callable region for every library and summarise it per donor and tissue.
4. Pair each tissue library with the donor's blood normal and write the pair manifest.
5. Flag libraries or pairs that fail the coverage, mapping-quality or identity thresholds.

## Expected outputs

- `samples.tsv` - one row per sequenced library.
- `pairs.tsv` - matched tissue/normal pairs with input paths.
- `qc/` - per-library alignment and coverage summaries.
- `pass_fail.tsv` - libraries and pairs accepted into downstream stages.

## Notes

The pair manifest is the contract between this stage and stages 01-05: downstream stages never re-derive pairing.

## Status

```
Status:   scaffold
Entry:    scripts/00_data_preparation.sh (to be added)
Owner:    GTOP-Network
```

Configuration is read from `config.sh`; start from `config.example.sh`. See [../README.md](../README.md) for stage-level documentation and [../ANALYSIS_PIPELINE.md](../ANALYSIS_PIPELINE.md) for shared conventions.
