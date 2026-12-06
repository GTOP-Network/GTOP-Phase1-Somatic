# 01 - Somatic variant calling

Detect candidate somatic single-nucleotide variants and small indels in each tissue sample relative to its matched blood normal, using the long-read and short-read data available for the cohort.

## Inputs

- `pairs.tsv` from stage 00, with paths to matched tissue and normal alignments.
- Reference genome FASTA and callable-region BED.
- Caller-specific resources such as a panel of normals and repetitive-region masks, listed in `resources/`.

## Workflow

1. Run the long-read somatic caller on each matched pair and retain read-level support for candidate sites.
2. Run the short-read somatic caller on the same pairs with the standard read-level filters.
3. Normalise, merge and annotate caller support to produce a consensus candidate set.
4. Record per-pair depth, variant allele fraction and caller concordance for every candidate.

## Expected outputs

- `calls/<pair>/<pair>.somatic.vcf.gz` - per-pair candidate calls.
- `consensus/cohort.somatic.candidates.vcf.gz` - cohort-level candidate set.
- `consensus/evidence.tsv.gz` - per-call evidence table.
- `qc/calling_summary.tsv` - per-pair counts and concordance statistics.

## Notes

Caller versions and parameters must be recorded per run; the evidence table is what stage 02 filters on.

## Status

```
Status:   scaffold
Entry:    scripts/01_call_somatic.sh (to be added)
Owner:    GTOP-Network
```

Configuration is read from `config.sh`; start from `config.example.sh`. See [../README.md](../README.md) for stage-level documentation and [../ANALYSIS_PIPELINE.md](../ANALYSIS_PIPELINE.md) for shared conventions.
