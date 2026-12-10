#!/usr/bin/env Rscript
# mutations: data.frame(sampleID, chr, pos, ref, mut), hg38 1-based; genes: gene-symbol vector.
# dndscv 0.0.1.0; hg38 reference: https://github.com/im3sanger/dndscv/tree/master/data
library(dndscv)

fit <- dndscv(as.data.frame(mutations), refdb = 'hg38', outmats = TRUE,
    max_muts_per_gene_per_sample = Inf, max_coding_muts_per_sample = Inf)
gene_set <- genesetdnds(fit, gene_list = genes)
