#!/usr/bin/env Rscript
# Portable rendering from the packaged inputs.
.source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
.file_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
.script_file <- if (length(.source_files)) tail(.source_files, 1)[[1]] else sub("^--file=", "", .file_arg[[1]])
.script_file <- normalizePath(.script_file, mustWork=TRUE)

source(file.path(dirname(.script_file), "..", "common.R"))
.paths <- figure_paths(.script_file, "FigS3a")
input_dir <- .paths$input
out_dir <- .paths$output
result_dir <- .paths$results
suppressPackageStartupMessages(library(ggplot2))
model_dir <- input_dir
d <- read.csv(file.path(model_dir, 'fullsample_rfe_feature_manifest.csv'), stringsAsFactors = FALSE)
d <- d[d$component == 'Elastic_Net', c('tissue', 'feature')]
stopifnot(!anyNA(d), !anyDuplicated(d))
frequency <- table(d$feature)
counts <- as.data.frame(table(as.integer(frequency)))
names(counts) <- c('n_tissues_selected', 'n_distinct_features')
counts$n_tissues_selected <- as.integer(as.character(counts$n_tissues_selected))
counts$n_selected_feature_entries <- counts$n_tissues_selected * counts$n_distinct_features
stopifnot(sum(counts$n_selected_feature_entries) == nrow(d), sum(counts$n_distinct_features) == 91L)
write.csv(counts, file.path(result_dir, 'rfe_feature_overlap_frequency.csv'), row.names = FALSE)
counts$frequency_label <- factor(counts$n_tissues_selected, levels = sort(counts$n_tissues_selected))
p <- ggplot(counts, aes(frequency_label, n_distinct_features)) +
  geom_col(width = 0.68, fill = '#758ECD') +
  scale_y_continuous(breaks = seq(0, 60, 10), expand = expansion(mult = c(0, 0.12))) +
  labs(x = 'Frequency', y = '# features') +
  theme_classic(base_size = 10.5) +
  theme(plot.title = element_text(face = 'plain', size = 11),
        axis.text = element_text(size = 10, colour = 'black'),
        axis.title = element_text(size = 10, colour = 'black', face = 'plain'),
        plot.margin = margin(6, 6, 5, 5))
grDevices::pdf(file.path(out_dir, 'FigS3a.pdf'), width = 2.2, height = 2.1)
print(p)
dev.off()
