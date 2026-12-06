# GTOP Phase 1 Somatic Pipeline: Overview and Conventions

This document gives the end-to-end view of the somatic pipeline and the conventions shared by all stages. Stage-level detail (inputs, workflow, outputs) is in [README.md](README.md).

## Workflow overview

```mermaid
flowchart LR
    A[00 Data preparation<br/>sample sheet, harmonised BAMs, matched pairs] --> B[01 Somatic variant calling<br/>long-read + short-read + consensus]
    B --> C[02 Filtering and annotation<br/>artefact removal, VEP]
    C --> D[03 Clonal architecture<br/>VAF modelling, clone trees]
    C --> E[04 Mutational signatures<br/>SBS/ID extraction]
    C --> F[05 Somatic xQTL<br/>expression and splicing association]
    D --> G[Manuscript figures]
    E --> G
    F --> G
```

## Stage conventions

Every stage follows the same layout:

```
<stage>/
├── README.md            # inputs, workflow, outputs, status
├── config.example.sh    # configuration template, copied to config.sh
├── scripts/             # runnable workflows (added as the stage is implemented)
└── resources/           # small reference tables tracked with the code
```

Rules:

1. **Configuration is external.** Nothing in `scripts/` hard-codes a path, a sample name or a compute partition. All such values come from `config.sh`, which is git-ignored.
2. **Inputs are read-only.** A stage never writes into another stage's output directory; derivatives go to the stage's own `output/` directory.
3. **Outputs are named after the sample sheet.** File names follow `<stage>.<cohort|sample>.<content>.<extension>` so that outputs can be traced back to the manifest.
4. **Every run is logged.** Each run writes a timestamped log and a JSON record of the tool versions and configuration used.
5. **Fail loudly.** A stage exits non-zero when an input is missing or a QC threshold fails; partial outputs are never promoted to the final results directory.

## Status tracking

Each stage README ends with a status block:

```
Status:   scaffold | in progress | complete
Entry:    path to the runnable entry point (once implemented)
Owner:    who maintains the stage
```

The table below is the single source of truth for stage status and is updated when a stage changes state.

| Stage | Status | Entry point |
|-------|--------|-------------|
| 00 Data preparation | scaffold | — |
| 01 Somatic variant calling | scaffold | — |
| 02 Filtering and annotation | scaffold | — |
| 03 Clonal architecture | scaffold | — |
| 04 Mutational signatures | scaffold | — |
| 05 Somatic xQTL | scaffold | — |
