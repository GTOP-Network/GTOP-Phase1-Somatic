#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(dndscv)})
args <- commandArgs(TRUE)
v <- fread(args[1]); groups <- fread(args[2]); out <- args[3]
v <- merge(v, groups[, .(sample, selection_group)], by = 'sample')
genes <- unique(fread(args[4])$gene_name)
for (group in c('Other', 'Selection')) {
    mutations <- unique(v[selection_group == group & !is.na(hg38_pos), .(
        sampleID = donor, chr = sub('^chr', '', hg38_chr), pos = as.integer(hg38_pos),
        ref = hg38_ref, mut = hg38_alt
    )])
    fit <- dndscv(as.data.frame(mutations), refdb = 'hg38', outmats = TRUE,
        max_muts_per_gene_per_sample = Inf, max_coding_muts_per_sample = Inf)
    saveRDS(fit, file.path(out, paste0(group, '.dndscv.rds')))
    fwrite(fit$sel_cv, file.path(out, paste0(group, '.gene_dnds.tsv')), sep = '\t')
    fwrite(as.data.table(fit$globaldnds, keep.rownames = 'metric'),
        file.path(out, paste0(group, '.global_dnds.tsv')), sep = '\t')
    selected_genes <- unique(fit$genemuts$gene[toupper(fit$genemuts$gene) %in% toupper(genes)])
    if (length(selected_genes) >= 2L) {
        gene_set <- genesetdnds(fit, gene_list = selected_genes)
        fwrite(as.data.table(gene_set$globaldnds_geneset, keep.rownames = 'metric'),
            file.path(out, paste0(group, '.cancer_gene_set_dnds.tsv')), sep = '\t')
        fwrite(as.data.table(gene_set$globaldnds_rest, keep.rownames = 'metric'),
            file.path(out, paste0(group, '.other_gene_set_dnds.tsv')), sep = '\t')
    }
}
