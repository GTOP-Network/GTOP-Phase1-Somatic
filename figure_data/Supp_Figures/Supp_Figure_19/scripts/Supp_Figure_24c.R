# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(code_file));KEY<-'07_Sul24c'
input_dir<-file.path(PACKAGE,'input','07_Sul24c');out_dir<-file.path(PACKAGE);result_dir<-file.path(PACKAGE,'validation_results')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
suppressPackageStartupMessages(library(ggplot2))
model_dir <- input_dir
d <- read.csv(file.path(model_dir, 'fullsample_rfe_feature_manifest.csv'), stringsAsFactors = FALSE)
d <- d[d$component == 'Elastic_Net', c('tissue', 'feature')]
d <- d[d$feature != 'log1p_mean_chrM_coverage', ]
stopifnot(!anyNA(d), !anyDuplicated(d))
frequency <- table(d$feature)
counts <- as.data.frame(table(as.integer(frequency)))
names(counts) <- c('n_tissues_selected', 'n_distinct_features')
counts$n_tissues_selected <- as.integer(as.character(counts$n_tissues_selected))
counts$n_selected_feature_entries <- counts$n_tissues_selected * counts$n_distinct_features
stopifnot(sum(counts$n_selected_feature_entries) == nrow(d), sum(counts$n_distinct_features) == length(unique(d$feature)))
write.csv(counts, file.path(result_dir, 'rfe_feature_overlap_frequency.csv'), row.names = FALSE)
counts$frequency_label <- factor(counts$n_tissues_selected, levels = sort(counts$n_tissues_selected))
p <- ggplot(counts, aes(frequency_label, n_distinct_features)) +
  geom_col(width = 0.65, fill = '#758ECD') +
  scale_y_continuous(breaks = seq(0, 60, 10), expand = expansion(mult = c(0, 0.12))) +
  labs(x = 'Frequency', y = '# features') +
  theme_classic(base_size = 10.5) +
  theme(plot.title = element_text(face = 'plain', size = 11),
        axis.text = element_text(size = 10, colour = 'black'),
        axis.title = element_text(size = 10, colour = 'black', face = 'plain'),
        plot.margin = margin(6, 6, 5, 5))
grDevices::pdf(file.path(out_dir, 'Supp_Figure_24c.pdf'), width = 2.2, height = 2.1)
print(p)
dev.off()
