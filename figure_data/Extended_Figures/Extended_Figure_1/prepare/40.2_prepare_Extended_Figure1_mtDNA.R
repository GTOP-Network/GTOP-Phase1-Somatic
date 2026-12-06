
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
#!/usr/bin/env Rscript
# Add final mtDNA drawing data from the author-supplied ZIP to the CNA input.
suppressPackageStartupMessages(library(data.table))
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)[1L])
project <- dirname(dirname(normalizePath(script)))
args <- commandArgs(TRUE)
zip_path <- if (length(args)) args[1L] else '/media/dubai/home/zhangyun/2024-2-19-Asian-GTEx/2026-03-30-Somatic/Extended_Data_Fig1_abc_GitHub.zip'

# 1. Validate the supplied 903 observations and 357 consistently annotated alleles.
member <- 'Extended Data Figure/Extended_Figure1/input/mtDNA_903_plot.tsv'
con <- unz(zip_path, member)
calls <- as.data.table(read.delim(con, check.names=FALSE))
keys <- c('CHROM','POS','REF','ALT')
alleles <- unique(calls[, c(keys,'SBS6','functional_category'), with=FALSE])
stopifnot(nrow(calls)==903L, nrow(alleles)==357L, !anyDuplicated(alleles, by=keys),
    all(calls$Mutect2_AF>.005 & calls$Mutect2_AF<.95))
spectrum <- c('T>C','C>T','C>A','C>G','T>G','T>A')
functions <- c('D-loop','Synonymous','Missense','LoF','rRNA','tRNA','Intergenic')
stopifnot(all(alleles$SBS6 %in% spectrum), all(alleles$functional_category %in% functions))

# 2. Match Matplotlib GaussianKDE's Scott bandwidth and 800-point evaluation.
vaf <- log10(100*calls$Mutect2_AF)
bandwidth <- sd(vaf)*length(vaf)^(-1/5)
grid <- seq(log10(.5),log10(95),length.out=800)
density <- data.frame(heteroplasmy=10^grid,
    density=vapply(grid,function(t) mean(dnorm(t,vaf,bandwidth)),numeric(1)))
count_categories <- function(column, levels) data.frame(category=levels,
    n=as.integer(table(factor(alleles[[column]],levels=levels))))
mito <- list(density=density,spectrum=count_categories('SBS6',spectrum),
    function_counts=count_categories('functional_category',functions),
    n_observations=nrow(calls),n_alleles=nrow(alleles),
    median_heteroplasmy_pct=median(100*calls$Mutect2_AF),
    percent_between_0.5_and_1=100*mean(calls$Mutect2_AF>.005 & calls$Mutect2_AF<.01),
    source_zip=basename(zip_path),density_bandwidth=bandwidth)
# Save drawing summaries only; no specimen identifiers are distributed.
path <- file.path(project,'input/Extended_Figure1.rds')
x <- readRDS(path); x$mito <- mito; saveRDS(x,path)
fwrite(data.table(panel=c('a','b','c'),unit=c('observation','unique allele','unique allele'),
    n=c(nrow(calls),nrow(alleles),nrow(alleles))),
    file.path(project,'validation/Extended_Figure1_abc_counts.tsv'),sep='\t')
Sys.chmod(c(path,script,file.path(project,'validation/Extended_Figure1_abc_counts.tsv')),'0755')
