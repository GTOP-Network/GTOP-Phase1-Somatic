# GTOP Phase 1 Somatic Analysis Pipeline

Each workflow directory contains one entry script, named after the directory, together with the helper scripts it calls. Paths to inputs, references and outputs are set at the top of the entry script. The numbered workflows are run in order; the two unnumbered directories are standalone workflows.

## 1. Genome assembly and assessment

**Input:** long-read and Hi-C reads for one sample, the reference genomes used for comparison, and the libraries used for completeness and flagging assessment.

**Workflow:** This workflow, located in `01_genome_assembly_and_assessment/`, builds a diploid assembly for the sample, corrects small errors, and assesses its continuity, completeness and accuracy against the references.

**Expected output:** one assembly per haplotype in FASTA format, together with assembly statistics, completeness reports and per-base assessment tracks.

## 2. Variant calling and filtering

**Input:** aligned whole-genome sequencing data for the donor, the reference genomes, the panel resources used to exclude recurrent artefacts, and the sample list.

**Workflow:** This workflow, located in `02_variant_calling_and_filtering/`, calls and filters SNVs, indels and structural variants, phases the calls, and applies panel-based filtering against a reference assembly panel. It is run once per reference build.

**Expected output:** filtered SNV/indel and structural-variant calls per reference, phased genotypes, and the summary statistics of the panel comparison.

## 3. mCA calling

**Input:** the aligned reads, the germline calls, phasing metadata for the samples in the run, and the cohort resources used for depth, copy-number and reference-bias correction.

**Workflow:** This workflow, located in `03_mCA_calling/`, phases the germline genotypes, corrects phase blocks, exports observed genotypes and calls mosaic copy-number alterations with the cohort priors.

**Expected output:** phased genotype files, per-sample mCA calls with copy-number classification, and the event-level depth annotations used downstream.

## 4. Deleterious variant scoring

**Input:** the unified mutation table and the coding annotation resources.

**Workflow:** This workflow, located in `04_deleterious_variant_scoring/`, annotates coding consequences and protein-level predictions and labels high-confidence loss-of-function variants.

**Expected output:** an annotated variant table with consequence, prediction scores and loss-of-function labels.

## 5. Regulatory variant scoring

**Input:** the unified mutation table, the regulatory annotation resources, the tissue ontology mapping and the precomputed model scores.

**Workflow:** This workflow, located in `05_regulatory_variant_scoring/`, prepares model inputs, collects per-variant regulatory predictions, annotates motif disruption and combines the predictions into a per-variant score.

**Expected output:** per-variant regulatory scores, the combined score table and the annotation files behind the corresponding figures.

## 6. Selection inference

**Input:** the unified mutation table, the measured sequencing depths and the curated driver-gene catalogue.

**Workflow:** This workflow, located in `06_selection_inference/`, prepares per-sample inputs, fits clonal-selection models, summarises the fitted parameters and estimates coding dN/dS.

**Expected output:** per-sample selection estimates, model fits, summary tables and dN/dS results.

## Mitochondrial SNV calling

**Input:** a manifest listing one alignment file per sample with its donor, tissue and QC status, and the mitochondrial references used for calling.

**Workflow:** This workflow, located in `mtSNV_calling/`, prepares mitochondrial alignments, calls somatic mtDNA SNVs, applies strand-bias and NUMT filters, and builds a consensus call set.

**Expected output:** per-sample and cohort-level somatic mtDNA SNV calls with heteroplasmy estimates.

## Somatic-age modelling

**Input:** the nuclear feature matrix, the candidate feature list, the per-tissue feature eligibility table and the mitochondrial coverage table.

**Workflow:** This workflow, located in `somatic_age_elastic_net/`, adjusts mitochondrial features for coverage, selects features per tissue, tunes and fits the elastic-net model with donor-level cross-validation, and evaluates the predictions.

**Expected output:** selected features, out-of-fold and donor-level predictions, per-tissue performance tables and the fitted models.
