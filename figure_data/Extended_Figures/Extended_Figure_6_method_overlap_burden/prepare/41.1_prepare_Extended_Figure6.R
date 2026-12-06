
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
#!/usr/bin/env Rscript
# Refresh protein-coding counts from all tissues, preserving donor-variant units.
suppressPackageStartupMessages(library(data.table))
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)[1L])
project <- dirname(dirname(normalizePath(script)))
source_dir <- '/media/dubai/home/zhangyun/2024-2-19-Asian-GTEx/2026-03-30-Somatic/2026-10-27-mtDNA/output/04_plot_functional_mtDNA_variants'
inclusion <- fread(file.path(source_dir, 'tissue_inclusion.tsv'))
stopifnot(all(inclusion$included))
z <- fread(file.path(source_dir, 'gene_donor_variants.tsv'))[gene_panel=='Protein-coding genes']
stopifnot(!anyDuplicated(z, by=c('donor','CHROM','POS','REF','ALT','gene')))
# Preserve the existing merged VUS class used by the final figure input.
path <- file.path(project, 'input/Extended_Figure6.rds')
x <- readRDS(path)
counts <- as.data.table(x$mito$gene_counts)
observed <- z[, .(n_donor_variants=.N,
    n_unique_alleles=uniqueN(.SD, by=c('CHROM','POS','REF','ALT'))),
    by=.(gene_panel,gene,prediction_class), .SDcols=c('CHROM','POS','REF','ALT')]
stopifnot(nrow(observed[!counts, on=c('gene_panel','gene','prediction_class')])==0L)
counts[gene_panel=='Protein-coding genes', `:=`(n_donor_variants=0L,n_unique_alleles=0L)]
counts[observed, on=c('gene_panel','gene','prediction_class'),
    `:=`(n_donor_variants=i.n_donor_variants,n_unique_alleles=i.n_unique_alleles)]
counts[, `:=`(plot_n_variants=n_donor_variants,counting_unit='donor_variant')]
summary <- counts[, .(n_donor_variants=sum(n_donor_variants),n_unique_alleles=sum(n_unique_alleles),
    plot_n_variants=sum(plot_n_variants),counting_unit='donor_variant'), by=.(gene_panel,gene,gene_start)]
setorder(summary,gene_start)
summary[, `:=`(displayed=plot_n_variants>0L,plot_order=NA_integer_)]
summary[displayed==TRUE,plot_order:=frank(-plot_n_variants,ties.method='first'),by=gene_panel]
counts[summary,on=c('gene_panel','gene'),`:=`(displayed=i.displayed,plot_order=i.plot_order)]
stopifnot(counts[gene_panel=='Protein-coding genes',sum(plot_n_variants)]==nrow(z))
x$mito$gene_counts <- as.data.frame(counts)
x$mito$gene_summary <- as.data.frame(summary)
x$mito$tissue_scope <- list(mode='all_sampled_tissues',n_tissues=nrow(inclusion),
    tissues=inclusion$Tissue,source_dir=source_dir,counting_unit='donor_variant')
saveRDS(x,path)
Sys.chmod(c(path,script),'0755')
message('Updated: ',nrow(inclusion),' tissues; ',nrow(z),' donor-variant-gene records.')
