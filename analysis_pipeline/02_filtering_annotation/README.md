# 02 - Filtering and annotation

Separate genuine somatic events from technical artefacts and annotate the retained calls for functional interpretation.

## Inputs

- `consensus/cohort.somatic.candidates.vcf.gz` and `consensus/evidence.tsv.gz` from stage 01.
- Panel-of-normals and blacklist resources.
- VEP cache and the GTOP transcript annotation.
- Alignment and coverage QC tables from stage 00.

## Workflow

1. Apply mapping-quality, strand-bias, read-position, base-quality and low-complexity filters.
2. Remove calls observed in the panel of normals and in known artefact regions.
3. Annotate retained calls with VEP against the GTOP transcript set, adding population allele frequencies.
4. Summarise the calls removed by each criterion and flag calls sensitive to depth thresholds.

## Expected outputs

- `cohort.somatic.filtered.vcf.gz` - filtered calls with a per-call FILTER field.
- `cohort.somatic.annotated.vcf.gz` - VEP-annotated calls.
- `gene_summary.tsv` - somatic events aggregated per gene, sample and tissue.
- `filtering_report.md` - counts removed per criterion.

## Status

```
Status:   scaffold
Entry:    scripts/02_filter_annotate.sh (to be added)
Owner:    GTOP-Network
```

Configuration is read from `config.sh`; start from `config.example.sh`. See [../README.md](../README.md) for stage-level documentation and [../ANALYSIS_PIPELINE.md](../ANALYSIS_PIPELINE.md) for shared conventions.
