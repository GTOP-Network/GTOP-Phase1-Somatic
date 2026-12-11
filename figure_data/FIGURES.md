# Figure Guide

What each main figure directory contains, panel by panel. The panel letters follow the manuscript figure legends; the file that draws a panel carries the same letters (for example `Figure_4/Fig4d.pdf` belongs to panel d of Figure 4).

Only the main figures are included in this repository. The extended-data and supplementary figure inputs are not part of this release.

Panels that are schematic drawings rather than code-generated plots are listed without an input table. All other panels have their data in the `input/` directory of the same figure.

## Figure_1 - atlas overview and variant discovery

| Panel | Content |
|-------|---------|
| a | Study design and the assembly-informed discovery workflow (schematic). |
| b | Age and sex distribution of the donor cohort (schematic). |
| c | Per-donor numbers and proportions of somatic variants detected with the donor-specific assembly and with GRCh38. |
| d | Genomic stratification of the variants shared between the two references and of the assembly-only variants. |
| e | Per-sample nuclear SNV/indel burden, mtDNA variant counts and CNA events across tissues, with base-substitution composition and donor annotations. |

## Figure_2 - tissue sharing and variant origin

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

## Figure_3 - mutational signatures

| Panel | Content |
|-------|---------|
| a | Signature contributions per sample, stratified by sex and ordered by age within each tissue. |
| b | Variance partitioning of signature proportions across tissue, donor and technical covariates. |
| c | Signature composition of the tissues of one representative donor. |
| d | Pairwise cosine similarities between SBS96 spectra by bootstrap. |
| e | SBS96 spectra of the same tissues. |

Panels c-e are drawn as a single three-page file.

## Figure_4 - mutation-based age estimates

| Panel | Content |
|-------|---------|
| b | Chronological age against predicted age, one panel per tissue. |
| c | Age profiles of the selected features across tissues, grouped by coefficient sign and feature family. |
| c_vertical | Vertical-layout variant of panel c. |
| d | Change in prediction error after removing assembly-unique variants, relative to matched random deletions. |
| e | Per-donor tissue age-gap heatmap with covariate annotations. |
| f_g | Signature-removal comparison of age-gap changes. |

Panels follow the delivered scripts and match the current manuscript legend by content.

## Figure_5 - putatively functional variants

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

## Adding a new figure

Create a directory named `Figure_N`, put the data tables in `input/` (with shared helper functions in `input/shared/`) and the plotting code in `scripts/`. Name the output file after the panels it contains, using the same letters as the manuscript legend.
