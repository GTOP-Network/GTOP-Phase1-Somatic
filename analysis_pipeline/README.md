# GTOP Phase 1 Somatic Analysis Pipeline

The pipeline is organised as seven workflow directories at the top level. Each directory holds its entry scripts, the helper scripts they call, and (where needed) a README with the exact inputs and outputs.

## Variant calling

`variant_calling/` detects and filters somatic SNVs and indels from whole-genome sequencing.

- **Single-sample calling** (`single-sample/`): one script per caller, run on each sample without a matched normal.
- **Paired-sample calling** (`paired-sample/`): one script per caller, run on a tumour-normal pair.
- **Filtering** (`filter_variants.py`): the exclusion rules applied to the merged candidate set, including consensus support, region overlap, clustering, homopolymer context and recurrent sites.

**Input:** aligned sequencing data for the sample or pair, the reference genome, the callable regions, and the resources named at the top of each script.

**Expected output:** per-sample or per-pair candidate calls, the merged candidate set, and the filtered variant table used by the downstream analyses.

## Mitochondrial SNV calling

`mtSNV_calling/` calls somatic mtDNA SNVs from matched tissues. The workflow runs in five steps in the same directory: `prepare_alignments.sh` realigns mitochondrial reads, `filter_fragments.py` removes fragments linking chrM to nuclear chromosomes, `run_mutect2.sh` and `run_mutserve.sh` run the two callers, and `filter_variants.py` with `strand_bias.R` applies the site filters. See the README in that directory for the exact order.

**Input:** the alignment file for each sample, the mitochondrial references and the caller resources listed in the scripts.

**Expected output:** per-sample somatic mtDNA calls with heteroplasmy estimates.

## Tissue-shared variant classification

`tissue_shared/` classifies tissue-shared variants as blood-derived or early developmental with a Beta mixture model and a phylogenetic EM. It provides R functions, not a command-line entry point; `blood_origin_functions.R` is sourced by the downstream analyses.

**Input:** a variant table (donor, variant, tissue, VAF, depth) and the matched blood VAF table.

**Expected output:** posterior blood-derived probabilities per variant and a per-variant origin classification.

## Genome assembly and assessment

`genome_assembly_and_assessment/` builds a haplotype-resolved diploid assembly for each donor, corrects small errors and assesses completeness and accuracy.

**Input:** long-read (and, where available, Hi-C) data for the sample, the comparison references and the assessment libraries.

**Expected output:** assemblies per haplotype with quality metrics and per-base assessment tracks.

## mCA calling

`mCA_calling/` phases germline genotypes, corrects phase blocks, exports observed genotypes and calls mosaic chromosomal alterations with the cohort priors.

**Input:** aligned WGS data, germline calls, phasing metadata and the cohort depth/copy-number resources.

**Expected output:** phased genotypes, per-sample mCA calls with copy-number classification, and the event-level annotations.

## Variant annotation and scoring

`variant_annotation_and_scoring/` prepares model inputs, collects regulatory predictions, annotates motif disruption and scores coding and non-coding somatic variants.

**Input:** the unified mutation table, the annotation resources, the tissue ontology and the precomputed model scores.

**Expected output:** per-variant annotation and score tables.

## Selection inference

`selection_inference/` fits clonal-selection models, summarises the fitted parameters and estimates coding dN/dS.

**Input:** the unified mutation table, measured sequencing depths and the curated driver-gene catalogue.

**Expected output:** per-sample selection estimates, model fits, summary tables and dN/dS results.
