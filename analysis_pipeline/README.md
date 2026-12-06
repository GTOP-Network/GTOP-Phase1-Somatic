# GTOP Phase 1 Somatic Analysis Pipeline: Detailed Documentation

This document describes the somatic data-processing and downstream-analysis workflows of GTOP Phase 1. For every stage it lists the principal inputs, the analytical procedure, the expected outputs and the planned entry point. Shared conventions (reference build, sample identifiers, directory layout) are defined in [../docs/CONVENTIONS.md](../docs/CONVENTIONS.md).

> **Status: scaffold.** Stage directories currently contain documentation and configuration templates. Scripts are added as each stage is implemented; the "Entry point" line of a stage names the file that will hold the runnable workflow.

## 1. Data preparation

### Sample and metadata assembly

**Input:** Donor and tissue metadata exported from the GTOP sample tracking system; specimen identifiers linking each tissue to its matched blood normal; sequencing batches and library preparation records.

**Workflow:** This workflow, located in `00_data_preparation/`, builds the analysis-ready sample sheet used by every downstream stage: one row per sequenced library, with donor, tissue, sample type (tumour/normal/other), assay (LRS/SRS), BAM/CRAM path and reference build.

**Expected output:** A validated sample sheet (TSV) and a machine-readable metadata JSON, together with a report of identifier mismatches that must be resolved before calling.

### Alignment harmonisation and quality control

**Input:** Per-library BAM/CRAM files aligned to the GTOP reference; the reference FASTA and its index; the callable-region BED.

**Workflow:** This workflow, located in `00_data_preparation/`, checks read groups against the sample sheet, verifies reference contigs and alignment statistics, recomputes coverage in matched tissue/normal pairs, and flags libraries below the coverage and mapping-quality thresholds required for somatic calling.

**Expected output:** Harmonised BAM/CRAM files with corrected read groups, per-library QC tables, matched-pair coverage summaries and a pass/fail list consumed by the calling stage.

### Matched-pair definition

**Input:** The validated sample sheet and donor-level metadata.

**Workflow:** This workflow, located in `00_data_preparation/`, pairs every tissue library with the donor's blood normal, resolves donors with multiple normal libraries, and writes the pair manifest used by the calling and filtering stages.

**Expected output:** A pair manifest (TSV) with `donor_id`, `tissue_sample_id`, `normal_sample_id` and the input file paths for both members of the pair.

## 2. Somatic variant calling

### Long-read somatic calling

**Input:** Matched tissue and blood-normal long-read alignments (PacBio HiFi), the reference FASTA, the callable-region BED and the pair manifest.

**Workflow:** This workflow, located in `01_somatic_variant_calling/`, runs the long-read somatic caller(s) selected for the project on each matched pair, retains read-level support for candidate sites, and records the evidence required by the filtering stage.

**Expected output:** Per-pair candidate somatic VCFs with read-support annotations, together with per-pair calling logs and summary counts.

### Short-read somatic calling

**Input:** Matched tissue and blood-normal short-read alignments, the reference FASTA, the callable-region BED and the pair manifest.

**Workflow:** This workflow, located in `01_somatic_variant_calling/`, runs the short-read somatic caller(s) on the same matched pairs, applies the standard read-level filters, and produces calls that can be intersected with the long-read results.

**Expected output:** Per-pair short-read somatic VCFs, per-pair summary statistics and a concordance table comparing long- and short-read candidates.

### Consensus call set

**Input:** Candidate calls from the long-read and short-read workflows, plus per-pair coverage summaries.

**Workflow:** This workflow, located in `01_somatic_variant_calling/`, normalises and merges the candidate sets, annotates the evidence supporting each call, and produces the cohort-level consensus set.

**Expected output:** A cohort-level somatic candidate VCF and a per-call evidence table listing caller support, read depth, variant allele fraction and pair identifiers.

## 3. Filtering and annotation

### Artefact filtering

**Input:** The cohort-level somatic candidate VCF, the per-call evidence table, panel-of-normals resources, and the alignment QC tables produced in stage 00.

**Workflow:** This workflow, located in `02_filtering_annotation/`, removes calls explained by mapping artefacts, strand bias, read-position bias, low complexity or recurrent technical error, applies the panel-of-normals filter, and flags calls that remain sensitive to depth thresholds.

**Expected output:** A filtered somatic VCF with a per-call FILTER field and a filtering report summarising how many calls each criterion removed.

### Functional annotation

**Input:** The filtered somatic VCF, the VEP cache and the transcript annotation used by GTOP.

**Workflow:** This workflow, located in `02_filtering_annotation/`, runs VEP with the GTOP transcript set, adds population allele frequencies, records the coding consequence and predicted impact of each call, and links calls to the genes and transcripts analysed downstream.

**Expected output:** An annotated somatic VCF and a gene-level summary table of somatic events per sample and per tissue.

## 4. Clonal architecture

### Variant allele fraction modelling

**Input:** The annotated somatic VCF with read counts, matched-pair purity and local copy-number estimates, and the coverage summaries from stage 00.

**Workflow:** This workflow, located in `03_clonal_architecture/`, converts read counts into corrected variant allele fractions, fits mixture models to the per-sample VAF distribution, and assigns each call to a candidate clone or to the subclonal tail.

**Expected output:** Per-call corrected VAFs and clone assignments, plus per-sample VAF histograms and model-fit diagnostics.

### Clone reconstruction

**Input:** Clone assignments and VAF estimates from the modelling step, together with the phylogenetic constraints implied by shared variants.

**Workflow:** This workflow, located in `03_clonal_architecture/`, builds per-donor clone trees, checks tree topology against the observed VAF ordering, and summarises how clone structure varies across tissues of the same donor.

**Expected output:** Per-donor clone trees in a machine-readable format, clone-level summary tables and figures for the manuscript.

## 5. Mutational signatures

### Signature extraction

**Input:** The filtered somatic VCF restricted to high-confidence calls, the reference genome for trinucleotide context, and the sample metadata.

**Workflow:** This workflow, located in `04_mutational_signatures/`, builds the SBS and ID matrices for each tissue and donor, extracts de novo signatures with the selected tool, and matches the extracted signatures to the reference catalogue.

**Expected output:** Per-sample mutational matrices, extracted signature exposures and a table of cosine similarities to known signatures.

### Tissue comparison

**Input:** Signature exposures, donor and tissue metadata, and, where available, donor age.

**Workflow:** This workflow, located in `04_mutational_signatures/`, compares signature composition across tissues and donors, tests for tissue-specific enrichment, and correlates exposures with donor-level covariates.

**Expected output:** Tissue-level signature composition tables, enrichment statistics and the data behind the corresponding manuscript panels.

## 6. Somatic xQTL

### Phenotype and genotype preparation

**Input:** Somatic calls from stage 03, gene- and transcript-level expression phenotypes from the GTOP pipelines, covariates and the matched germline genotypes.

**Workflow:** This workflow, located in `05_somatic_xqtl/`, encodes somatic status per gene and sample, aligns phenotypes with genotypes and covariates, and produces the input tables required by the association model.

**Expected output:** Association-ready phenotype, genotype and covariate files, together with a QC table of sample overlap.

### Association testing

**Input:** The association-ready inputs and the model specification documented in the stage README.

**Workflow:** This workflow, located in `05_somatic_xqtl/`, fits the somatic association model, applies the project-wide multiple-testing correction, and reports effect sizes with confidence intervals.

**Expected output:** Association summary statistics, a significance table and the candidate gene list carried into the integration analysis.

## 7. Integration and figures

**Input:** Outputs of stages 02-06 and the germline results from the companion GTOP repository.

**Workflow:** The integration notebooks and scripts assemble the somatic results into the tables and panels reported in the manuscript. Figure code lives in [../figure_generation/](../figure_generation/).

**Expected output:** Final analysis tables and manuscript figures.
