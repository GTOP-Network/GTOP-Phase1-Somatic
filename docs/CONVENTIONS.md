# Shared Conventions

These rules apply to every stage of the somatic pipeline. They exist so that outputs from different stages can be joined without manual curation.

## Reference resources

| Item | Value |
|------|-------|
| Genome build | GRCh38 / hg38, as used by the GTOP germline pipelines |
| Transcript annotation | GTOP enhanced transcript set (novel transcripts + GENCODE) |
| Callable regions | GTOP callable-region BED, shared with the germline analyses |
| Chromosome naming | Ensembl style (`1`, `2`, ..., `X`, `Y`, `MT`) unless a tool requires the `chr` prefix, in which case the mapping is done in the stage and recorded in its README |

Reference files are never copied into this repository. They are referenced through `config.sh`.

## Sample identifiers

| Field | Definition | Example |
|-------|------------|---------|
| `donor_id` | Donor identifier from the GTOP cohort | `GTOP-001` |
| `sample_id` | Sequenced library identifier | `GTOP-001-liver-LRS` |
| `tissue` | Ontology-aligned tissue label | `liver` |
| `sample_type` | `normal`, `tissue` or `other` | `tissue` |
| `assay` | `LRS` or `SRS` | `LRS` |

Identifiers are stable: once a sample appears in `samples.tsv` its identifier is never reused or renamed. Corrections are recorded as new rows with a note, not as in-place edits.

## Directory conventions

```
<project>/
├── analysis_pipeline/<stage>/    # code and documentation (this repository)
├── output/<stage>/               # stage outputs (git-ignored)
├── logs/<stage>/                 # run logs and tool-version records (git-ignored)
└── resources/                    # small reference tables tracked with the code
```

Large inputs, alignments and intermediate files live outside the repository and are referenced by absolute path from `config.sh`.

## Run metadata

Every run writes `<stage>.run.json` next to its outputs containing:

- the stage name and version of the entry script;
- the git commit of this repository (`git rev-parse HEAD`);
- the values of the configuration variables used, with secrets redacted;
- the tool names and versions invoked;
- start and end timestamps and the exit status.

## Quality control

A stage fails (non-zero exit) when:

- an input listed in the configuration is missing or unreadable;
- the sample sheet and the input files disagree on identifiers;
- a stage-specific QC threshold is not met, unless `ALLOW_QC_FAIL=1` is set explicitly;
- an output file would overwrite an existing result from a different run without `FORCE=1`.

Failed runs keep their logs and write nothing to the stage's final output directory.
