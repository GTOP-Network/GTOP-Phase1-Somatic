#!/usr/bin/env Rscript
# Portable rendering from the packaged inputs.
.source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
.file_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
.script_file <- if (length(.source_files)) tail(.source_files, 1)[[1]] else sub("^--file=", "", .file_arg[[1]])
.script_file <- normalizePath(.script_file, mustWork=TRUE)

source(file.path(dirname(.script_file), "..", "common.R"))
.paths <- figure_paths(.script_file, "FigS1")
input_dir <- .paths$input
out_dir <- .paths$output
result_dir <- .paths$results
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
model_dir <- input_dir
path <- fread(file.path(model_dir, 'current_cohort_rfe_size_path.csv'))
summary <- fread(file.path(model_dir, 'current_cohort_rfe_size_summary.csv'))
counts <- fread(file.path(model_dir, 'panel_order_sample_donor_counts.csv'))
order_t <- counts[order(-pearson_r), tissue]
stopifnot(nrow(path) == 81, all(path$n_features > 0), all(is.finite(path$mae)))
best <- path[summary, on = .(clock, n_features = optimal_n_features), nomatch = 0]
stopifnot(nrow(best) == 9)
for (t in order_t) {
  stopifnot(abs(best[clock == t, mae] - min(path[clock == t, mae])) < 1e-10)
}
labels <- setNames(sprintf('%s (%d/%d)',
  gsub('_', ' ', summary$clock), counts$n_sample[match(summary$clock, counts$tissue)],
  counts$n_donor[match(summary$clock, counts$tissue)]), summary$clock)
path[, clock := factor(clock, levels = order_t)]
best[, clock := factor(clock, levels = order_t)]
fwrite(path[, .(tissue = clock, n_features, mae, pearson_r,
               selected = n_features == summary$optimal_n_features[match(clock, summary$clock)])],
       file.path(result_dir, 'rfe_count_search_plot_data.csv'))
base <- theme_bw(base_size = 8) + theme(
  plot.background = element_rect(fill = 'white', colour = NA),
  panel.background = element_rect(fill = 'white', colour = NA),
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_blank(),
  axis.text = element_text(colour = 'black', face = 'plain'),
  axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
  axis.title = element_text(colour = 'black', face = 'plain', size = 9),
  strip.background = element_rect(fill = 'white'),
  strip.text = element_text(face = 'plain', size = 7.5),
  plot.title = element_text(face = 'plain', size = 10),
  plot.caption = element_text(size = 6.5, hjust = 0),
  panel.spacing = unit(.5, 'lines'), plot.margin = margin(4, 4, 4, 4))
suppressPackageStartupMessages(library(patchwork))
long <- melt(path, id.vars = c('clock', 'n_features'),
             measure.vars = c('mae', 'pearson_r'),
             variable.name = 'metric', value.name = 'value')
chosen_long <- melt(best[, .(clock, n_features, mae, pearson_r)],
                    id.vars = c('clock', 'n_features'),
                    measure.vars = c('mae', 'pearson_r'),
                    variable.name = 'metric', value.name = 'value')
metric_labels <- c(mae = 'MAE (years)', pearson_r = 'Pearson r')
plots <- lapply(order_t, function(t) {
  ggplot(long[clock == t], aes(n_features, value)) +
    geom_line(colour = '#3C5488', linewidth = .4) +
    geom_point(colour = '#3C5488', size = 1.1) +
    geom_vline(data = chosen_long[clock == t], aes(xintercept = n_features),
               colour = '#B85C38', linetype = 'dashed', linewidth = .3) +
    geom_point(data = chosen_long[clock == t], colour = '#B85C38', size = 1.8) +
    scale_x_continuous(trans = 'log2', breaks = c(3, 8, 16, 32, 64, 128)) +
    facet_grid(metric ~ ., scales = 'free_y',
               labeller = labeller(metric = metric_labels)) +
    labs(title = labels[[t]], x = NULL, y = NULL) + base +
    theme(plot.title = element_text(size = 8, face = 'plain', hjust = .5),
          strip.text.y = element_text(size = 7, face = 'plain'),
          axis.text = element_text(size = 7, colour = 'black'),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
          plot.margin = margin(3, 2, 3, 2))
})
shared_x_title <- patchwork::wrap_elements(full = grid::textGrob(
  '#RFE features (log2 scale)', gp = grid::gpar(fontsize = 9, col = 'black')))
combined <- (wrap_plots(plots, ncol = 3) / shared_x_title) +
  plot_layout(heights = c(1, 0.055))
grDevices::pdf(file.path(out_dir, 'FigS1.pdf'),
               width = 5.5, height = 5.7, bg = 'white')
print(combined)
dev.off()
