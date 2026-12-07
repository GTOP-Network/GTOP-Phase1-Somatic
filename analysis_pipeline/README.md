# GTOP Phase 1 Somatic Analysis Pipeline

The pipeline is organised in three parts. Each directory holds its own entry scripts, the helper scripts they call, and a README with the exact inputs and outputs.

## Variant calling

`variant_calling/` detects and filters somatic SNVs and indels from whole-genome sequencing.

- **Single-sample calling** (`single-sample/`): one script per caller, run on each sample without a matched normal.
- **Paired-sample calling** (`paired-sample/`): one script per caller, run on a tumour-normal pair.
- **Filtering** (`filter_variants.py`): the exclusion rules applied to the merged candidate set, including consensus support, region overlap, clustering, homopolymer context and recurrent sites.

**Input:** aligned sequencing data for the sample or pair, the reference genome, the callable regions, and the resources named at the top of each script.

**Expected output:** per-sample or per-pair candidate calls, the merged candidate set, and the filtered variant table used by the downstream analyses.

## Mitochondrial SNV calling

`mtSNV_calling/` calls somatic mtDNA SNVs from matched tissues. It takes a manifest with one alignment file per sample, prepares mitochondrial alignments, calls and filters SNVs, and builds the consensus call set.

**Input:** the sample manifest, the mitochondrial references, and the caller resources listed in the script.

**Expected output:** per-sample and cohort-level somatic mtDNA calls with heteroplasmy estimates.

## Genome, mCA and selection analyses

`zhangyun_analysis_pipeline/` contains the analyses built on the donor assemblies and germline calls:

- `genome_assembly_and_assessment/` - diploid assembly of each donor and its quality assessment.
- `mCA_calling/` - phasing, copy-number classification and mosaic chromosomal alteration calling.
- `variant_annotation_and_scoring/` - coding and regulatory annotation and scoring of somatic variants.
- `selection_inference/` - clonal-selection modelling and dN/dS inference.

**Input:** long-read and Hi-C data, aligned WGS data, germline calls and the reference resources named at the top of each entry script.

**Expected output:** assemblies with quality metrics, phased genotypes and mCA calls, per-variant annotation and scores, and per-sample selection estimates.
