
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
#!/usr/bin/env Rscript
# Refresh only Supplementary 19b from completed MOBSTER support summaries.
suppressPackageStartupMessages(library(data.table))
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)[1L])
project <- dirname(dirname(normalizePath(script)))
source_dir <- '/media/dubai/home/zhangyun/2024-2-19-Asian-GTEx/2026-03-30-Somatic/2026-11-12-mobster/output/06_plot_scifer_support'
paths <- file.path(source_dir,c('stacked_bar_data.tsv','logistic_mixed_test.tsv'))
d <- fread(paths[1]); test <- fread(paths[2])
stopifnot(nrow(test)==1L,all(d$support %in% c('Supported','Not supported')),
    all(abs(d[,sum(percentage),by=scifer_group]$V1-100)<1e-8),
    sum(d$n)==test$n_bar_samples,test$n_excluded_unavailable==0L,
    test$tissue_adjusted,test$donor_adjusted,test$convergence=='OK')
path <- file.path(project,'input/Supp_Figure_19.rds')
x <- readRDS(path)
x$mobster <- list(plot_data=as.data.frame(d),logistic_test=as.data.frame(test),
    denominator='All matched samples; unavailable MOBSTER calls count as Not supported',
    test_denominator='Same support endpoint; constant-outcome tissues excluded from GLMM only',
    provenance=data.frame(path=paths,bytes=file.info(paths)$size))
saveRDS(x,path)
Sys.chmod(c(script,path),'0755')
