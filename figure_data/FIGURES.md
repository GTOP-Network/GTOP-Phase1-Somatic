# Figure Guide

What each figure directory contains, panel by panel. The panel letters follow the manuscript figure legends; the file that draws a panel carries the same letters (for example `Figure_4/03_Fig4d.pdf` belongs to panel d of Figure 4).

Panels that are schematic drawings rather than code-generated plots are listed without an input table. All other panels have their data in the `input/` directory of the same figure.

## Main figures

### Figure_1 - atlas overview and variant discovery

| Panel | Content |
|-------|---------|
| a | Study design and the assembly-informed discovery workflow (schematic). |
| b | Age and sex distribution of the donor cohort (schematic). |
| c | Per-donor numbers and proportions of somatic variants detected with the donor-specific assembly and with GRCh38. |
| d | Genomic stratification of the variants shared between the two references and of the assembly-only variants. |
| e | Per-sample nuclear SNV/indel burden, mtDNA variant counts and CNA events across tissues, with base-substitution composition and donor annotations. |

### Figure_2 - tissue sharing and variant origin

| Panel | Content |
|-------|---------|
| a | Leave-one-tissue-out contribution of each tissue to blood-derived and early developmental variants. |
| b | Counts of blood-derived and early developmental variants by clonal-haematopoiesis status. |
| c | Network linking tissues to genes carrying putative blood-derived variants, grouped by biological process. |
| d | VAF of early developmental variants by the fraction of tissues sharing them. |
| e | VAF of variants shared across germ layers and within a germ layer. |
| f | VAF-weighted tissue phylogeny with substitution-class composition at the nodes. |
| g | Mean absolute VAF ratio between tissue pairs at fixed VAF-ratio percentiles. |
| h | Donor age against the absolute log2 VAF ratio for tissue pairs with marked asymmetry. |

### Figure_3 - mutational signatures

| Panel | Content |
|-------|---------|
| a | Signature contributions per sample, stratified by sex and ordered by age within each tissue. |
| b | Variance partitioning of signature proportions across tissue, donor and technical covariates. |
| c | Signature composition of the tissues of one representative donor. |
| d | Pairwise cosine similarities between SBS96 spectra by bootstrap. |
| e | SBS96 spectra of the same tissues. |

Panels c-e are drawn as a single three-page file.

### Figure_4 - mutation-based age estimates

| Panel | Content |
|-------|---------|
| a | Overview of the tissue-specific age-prediction model (schematic). |
| b | Chronological age against predicted age, one panel per tissue. |
| c | Age profiles of the selected features across tissues, grouped by coefficient sign. |
| d | Heatmap of tissue age gaps across donors with covariate annotations. |
| e | Change in prediction error after removing selected variants, relative to matched random deletions. |

### Figure_5 - putatively functional variants

| Panel | Content |
|-------|---------|
| a | Proportion of samples carrying 0 to 4 or more putatively deleterious variants, per tissue. |
| b | Genomic distribution of prioritized variants by regulatory class and priority score. |
| c | Enrichment of prioritized variants near genes with allele-specific expression. |
| d | Predicted allelic effect of a somatic variant at the DLEC1 promoter. |
| e | Reporter assay for the wild-type and mutant constructs. |
| f | Deleterious variants in cancer driver genes across tissues. |
| g | Clonal-selection probabilities across samples. |
| h | Proportion of samples with selection evidence by variant class. |
| i | VAF distributions of deleterious variants by gene class. |

## Extended Data figures

### Extended_Figures/Extended_Figure_1 - mtDNA and copy-number landscape

| Panel | Content |
|-------|---------|
| a | Heteroplasmy distribution of mtDNA variants. |
| b | Substitution classes of mtDNA variants. |
| c | Functional annotation of mtDNA variants. |
| d | Distribution of autosomal CNAs across chromosomes and tissues. |
| e | Age against median cell fraction of autosomal CNAs. |
| f | Age against Y-chromosome loss. |

### Extended_Figures/Extended_Figure_2 - mutation burden across tissues

| Panel | Content |
|-------|---------|
| a | Mutation burden in the newly profiled tissue types. |
| b | Proportion of unique variants found in the newly profiled tissues. |

### Extended_Figures/Extended_Figure_3 - de novo component comparison

| Panel | Content |
|-------|---------|
| a | Cosine similarity between SPE and HDP components within each tissue. |
| b | Cosine similarity between SPE and MuSiCal components within each tissue. |
| c-e | Cross-tissue cosine similarity matrices for SPE, HDP and MuSiCal. |

### Extended_Figures/Extended_Figure_4 - mutation spectra of the extracted components

96-class substitution spectra of the nine de novo components, one spectrum per component.

### Extended_Figures/Extended_Figure_5 - signature distribution

| Panel | Content |
|-------|---------|
| a | Mutation burden and signature contributions per sample. |
| b | Proportions of the clock-like signatures SBS1, SBS5 and SBS40a across tissues. |
| c | Reconstruction cosine similarity with and without mismatch-repair signatures. |

### Extended_Figures/Extended_Figure_6 - deleterious variant predictions

| Panel | Content |
|-------|---------|
| a | Overlap of the deleteriousness predictions from the seven methods. |
| b | Proportion of variants supported by at least one method. |
| c | Functional annotation of somatic mtDNA variants per gene. |
| d | Number of deleterious variants per donor, by tissue. |

## Supplementary figures

`Supp_Figures/` holds one directory per supplementary figure. The panel content follows the supplementary legends:

- `Supp_Figure_1` - genetic ancestry of the cohort (a, b).
- `Supp_Figure_2` - sequencing and assembly quality control (a-j).
- `Supp_Figure_3` - somatic variant quality control (a, d, e, f).
- `Supp_Figure_4` - alignment quality of assembly-only variants (a-e, f, g, h).
- `Supp_Figure_5` - mutation burden against gene expression.
- `Supp_Figure_6` - mutation burden across tissues and donors.
- `Supp_Figure_7` - model for blood-derived variants (a, b, c).
- `Supp_Figure_8` - lineage reconstruction with and without blood-derived variants.
- `Supp_Figure_9` - VAF asymmetry of early developmental variants (a, b, c).
- `Supp_Figure_10` - donor age against VAF asymmetry within tissue pairs.
- `Supp_Figure_11` - SBSN comparison with COSMIC signatures and muscle spectra (a, b, d, e).
- `Supp_Figure_12` - mutational process comparison across tissues and donors.
- `Supp_Figure_13` - within-donor signature and spectrum variation (a, b, c).
- `Supp_Figure_14` - age association of SNV counts and feature selection (a-c).
- `Supp_Figure_15` - permutation tests and selected-feature variation (a-d).
- `Supp_Figure_16` - within-donor tissue age-gap heterogeneity (a-d).
- `Supp_Figure_18` - priority of regulatory somatic variants (a, b).
- `Supp_Figure_19` - enrichment and selection of deleterious variants (a-d).
- `Supp_Figure_20` - representative candidate driver mutations (a-f).
- `Supp_Figure_21` - pathway-level summary of age-related modules.
- `Supp_Figure_23` - tissue-level correlation of age gaps.

## Adding a new figure

Create a directory named `Figure_N`, `Extended_Figure_N` or `Supp_Figure_N`, put the data tables in `input/`, the plotting code in `scripts/`, and (optionally) the code that builds the input tables in `prepare/`. Name the output file after the panels it contains, using the same letters as the manuscript legend.
