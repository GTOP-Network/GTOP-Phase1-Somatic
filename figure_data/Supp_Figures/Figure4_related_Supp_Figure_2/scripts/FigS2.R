#!/usr/bin/env Rscript
# Portable rendering from the packaged inputs.
.source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
.file_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
.script_file <- if (length(.source_files)) tail(.source_files, 1)[[1]] else sub("^--file=", "", .file_arg[[1]])
.script_file <- normalizePath(.script_file, mustWork=TRUE)

source(file.path(dirname(.script_file), "..", "common.R"))
.paths <- figure_paths(.script_file, "FigS2")
input_dir <- .paths$input
out_dir <- .paths$output
result_dir <- .paths$results
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(jsonlite)})
root <- input_dir
n_perm <- 100000L
seed <- 20261009L
scenarios <- c('keep_tissue_shared','remove_DSA_unique')
scenarios <- scenarios[file.exists(file.path(root,scenarios,'permutation',
                                               'per_tissue_permutation_summary.csv'))]
for (scenario in scenarios) {
  out <- file.path(root,scenario,'permutation')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  d <- fread(file.path(root,scenario,'model','donor_level_predictions.csv'))
  sample_pred <- fread(file.path(root,scenario,'model','oof_predictions.csv'))
  counts <- sample_pred[,.(n_sample=.N,n_donor=uniqueN(donor)),by=tissue]
  stopifnot(nrow(d)==293L,uniqueN(d$donor)==68L,!anyDuplicated(d[,.(tissue,donor)]))
  stats <- fread(file.path(out,'per_tissue_permutation_summary.csv'))
  null <- fread(file.path(out,'per_tissue_permutation_values.csv'))
  tissue_order <- stats$tissue
  labs_t <- setNames(sprintf('%s (%d/%d)',gsub('_',' ',counts$tissue),
                            counts$n_sample,counts$n_donor),counts$tissue)
  stats[,tissue:=factor(tissue,levels=tissue_order)]
  null[,tissue:=factor(tissue,levels=tissue_order)]
  for (metric in c('r2')) {
    observed_col <- if(metric=='r') 'pearson_r' else 'actual_r2'
    null_col <- if(metric=='r') 'permuted_r' else 'permuted_r2'
    ann <- copy(stats)
    ann[,label:=sprintf('%s = %.2f\nP = %.2g',if(metric=='r') 'r' else 'r²',
                         get(observed_col),permutation_p)]
    p <- ggplot(null,aes(x=.data[[null_col]]))+
      geom_histogram(bins=45,fill='#AAB8CD',colour=NA)+
      geom_vline(data=stats,aes(xintercept=.data[[observed_col]]),
                 colour='#B85C38',linewidth=.5)+
      geom_text(data=ann,aes(x=Inf,y=Inf,label=label),inherit.aes=FALSE,
                hjust=1.05,vjust=1.1,size=2.4)+
      facet_wrap(~tissue,ncol=3,labeller=labeller(tissue=labs_t))+
      labs(x=if(metric=='r') 'Permuted Pearson r' else 'Permuted Pearson r²',
           y='Permutation count',caption=NULL)+
      theme_bw(base_size=8)+theme(panel.grid=element_blank(),
        panel.background=element_rect(fill='white'),plot.background=element_rect(fill='white',colour=NA),
        strip.background=element_rect(fill='white'),strip.text=element_text(face='plain',size=7.5),
        axis.text=element_text(colour='black'),axis.title=element_text(colour='black',face='plain'),
        plot.caption=element_text(size=6.5,hjust=0))
    grDevices::pdf(file.path(out_dir,'FigS2.pdf'),
                   width=5.4,height=5.2,bg='white')
    print(p);dev.off()
  }
  print(stats)
}
