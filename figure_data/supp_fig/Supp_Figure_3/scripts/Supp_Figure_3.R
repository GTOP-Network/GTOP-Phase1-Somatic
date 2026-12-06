#!/usr/bin/env Rscript
# Supplementary Figure 3: somatic SNV proximity to germline variants
# Final plotting data only; no upstream analysis is run.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_3.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_3', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. Pooled proportions at 50 bp
rates <- as.data.table(figure_data$rates)
tests <- as.data.table(figure_data$tests)
curve <- as.data.table(figure_data$curve)
types <- c('SNV', 'Indel', 'SV')
colours <- c('DSA-unique' = '#B65844', 'shared' = '#8b9dc5')
type_colours <- c('SNV' = '#8b9dc5', 'Indel' = '#247e87', 'SV' = '#933628')
for (d in list(rates, tests, curve))
    d[, germline_type := factor(germline_type, levels = types)]
rates[, group := factor(group, levels = names(colours))]
# Match the displayed manuscript brackets; exact original CI and P are frozen.
tests[, `:=`(bracket_y = bar_top * 1.10, tip_y = bar_top * 1.05, text_y = bar_top * 1.17)]
base <- theme_classic(base_size = 11, base_family = plot_family) +
    theme(strip.background = element_blank(), strip.text = element_text(size = 11),
        axis.text = element_text(colour = 'black'), legend.position = 'none')
p_a <- ggplot(rates, aes(group, percent, fill = group)) +
    geom_col(colour = NA, width = .65) +
    geom_errorbar(aes(ymin = ci_low_percent, ymax = ci_high_percent), width = .18, linewidth = .4) +
    geom_segment(data = tests, aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y), inherit.aes = FALSE) +
    geom_segment(data = tests, aes(x = 1, xend = 1, y = tip_y, yend = bracket_y), inherit.aes = FALSE) +
    geom_segment(data = tests, aes(x = 2, xend = 2, y = tip_y, yend = bracket_y), inherit.aes = FALSE) +
    geom_text(data = tests, aes(x = 1.5, y = text_y, label = p_label),
        inherit.aes = FALSE, family = plot_family, size = 3.1) +
    facet_wrap(~germline_type, nrow = 1, scales = 'free_y', drop = FALSE) +
    scale_x_discrete(labels = c('DSA-unique' = 'DSA-only', 'shared' = 'Shared')) +
    scale_fill_manual(values = colours) +
    scale_y_continuous(expand = expansion(mult = c(0, .08))) +
    labs(x = NULL, y = 'Somatic SNVs near germline\nvariants (%)') + base +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
save_panel(p_a, 'a', 6.8, 3.6)

#%% ------------------------ 2. Odds ratios across distance thresholds
curve[, distance := factor(window_bp, levels = c(10, 20, 50, 100))]
curve <- curve[is.finite(odds_ratio) & odds_ratio > 0 & is.finite(ci_low) & ci_low > 0 & is.finite(ci_high)]
p_b <- ggplot(curve, aes(distance, odds_ratio, colour = germline_type, group = germline_type)) +
    geom_hline(yintercept = 1, linetype = 2, colour = 'grey50') +
    geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = .15, linewidth = .4) +
    geom_line(linewidth = .6) + geom_point(size = 2) +
    facet_wrap(~germline_type, nrow = 1, drop = FALSE) +
    scale_colour_manual(values = type_colours) +
    scale_y_log10(breaks = c(1, 2, 5, 10, 20, 50)) +
    labs(x = 'Distance (bp)', y = 'Odds ratio (95% CI)') + base
save_panel(p_b, 'b', 7.0, 3.6)
