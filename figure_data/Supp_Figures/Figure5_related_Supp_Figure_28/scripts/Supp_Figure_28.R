#!/usr/bin/env Rscript
# Supplementary Figure 28: regulatory priority scores and ASE
# Final plotting data only; no upstream analysis is run.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_28.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_28', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

# Panel a is an author-assembled schematic. Its editable source was not found;
# the supplied composite PNG is retained under reference/, outside this RDS.

#%% ------------------------ 1. Historical score counts and regulatory proportions
d <- as.data.table(figure_data$trend)
base <- theme_classic(base_size = 11, base_family = plot_family) +
    theme(axis.text = element_text(colour = 'black'))
p_b <- ggplot(d, aes(score_threshold, n_variants)) +
    geom_col(width = .7, fill = '#a7b2c5', colour = NA) +
    scale_x_continuous(breaks = d$score_threshold) +
    scale_y_log10(breaks = 10^(0:5), labels = function(x) format(x, scientific = FALSE, trim = TRUE),
        expand = expansion(mult = c(0, .08))) +
    labs(x = 'Priority score', y = '# Variants') + base
save_panel(p_b, 'b', 3.8, 3.3)
# Keep the manuscript's lower display bound for a P value that underflows.
stopifnot(figure_data$trend_test$log10_p < -300)
p_c <- ggplot(d, aes(score_threshold, regulatory_percentage)) +
    geom_line(colour = '#bd5a45', linewidth = .6) +
    geom_point(colour = '#bd5a45', size = 2) +
    annotate('text', x = min(d$score_threshold), y = 6,
        label = 'Cochran-Armitage test\nP < 1e-300', family = plot_family,
        size = 3, hjust = 0, vjust = 0) +
    scale_x_continuous(breaks = d$score_threshold) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
        expand = expansion(mult = c(0, .06))) +
    labs(x = 'Priority score', y = 'Variants in regulatory regions (%)') + base
save_panel(p_c, 'c', 3.8, 3.3)

#%% ------------------------ 2. Historical TSS-window ASE comparisons, panel d
s <- as.data.table(figure_data$tss_summary)
tests <- as.data.table(figure_data$tss_tests)
groups <- c('Top 1% present', 'Other somatic only')
d <- rbindlist(list(
    s[, .(flank_bp, priority_group, fill_class = priority_group, percentage = 100 * n_significant / n_tested)],
    s[, .(flank_bp, priority_group, fill_class = 'Nonsignificant ASE', percentage = 100 * (n_tested - n_significant) / n_tested)]))
flanks <- c(5000, 10000, 15000, 20000, 25000)
d[, `:=`(flank = factor(flank_bp, levels = flanks, labels = paste0(flanks / 1000, ' kb')),
    priority_group = factor(priority_group, levels = groups),
    fill_class = factor(fill_class, levels = c('Nonsignificant ASE', groups)))]
tests[, `:=`(flank = factor(flank_bp, levels = flanks, labels = paste0(flanks / 1000, ' kb')),
    label = sprintf('P = %.4f', p_value))]
colours <- c('Top 1% present' = '#6874b4', 'Other somatic only' = '#4bb9b9',
    'Nonsignificant ASE' = 'grey80')
p_d <- ggplot(d, aes(priority_group, percentage, fill = fill_class)) +
    geom_col(width = .57, colour = NA, position = 'stack', na.rm = TRUE) +
    geom_text(data = tests, aes(x = 1.5, y = 107, label = label),
        inherit.aes = FALSE, family = plot_family, size = 3) +
    facet_wrap(~flank, ncol = 5L, drop = FALSE) +
    scale_fill_manual(values = colours, name = NULL, breaks = c(groups, 'Nonsignificant ASE'),
        labels = c('Significant: Prioritized', 'Significant: Other', 'Non-significant')) +
    guides(fill = guide_legend(nrow = 1L)) +
    scale_x_discrete(labels = c('Prioritized\nvariants', 'Other variants'), drop = FALSE) +
    scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = 'ASE-events (%)') + base +
    theme(legend.position = 'bottom', legend.text = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.background = element_blank(), strip.text = element_text(face = 'bold'),
        panel.spacing = grid::unit(.8, 'lines'))
save_panel(p_d, 'd', 11, 3.9)
