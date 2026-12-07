#!/usr/bin/env Rscript
# Supplementary Figure 32: Anonymous example: age gaps and fitted signature activities
# One final plotting input; historical analyses are not executed.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_32.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_32', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE, limitsize = FALSE)
}

#%% ------------------------ 1. Anonymous example scatter, exact sample-level data
data <- as.data.table(figure_data$data)
data[, tissue := factor(tissue, levels = figure_data$tissue_levels)]
stopifnot(is.character(figure_data$display_label), !any(c('age_years', 'chronological_age') %in% names(data)))
d <- data[correlation_input == TRUE]
p_scatter <- ggplot(d, aes(donor_tissue_gap_z, selection_probability)) +
    geom_vline(xintercept = figure_data$fast_z, linetype = 'dashed', colour = 'grey65', linewidth = .4) +
    geom_hline(yintercept = figure_data$selection_cutoff, linetype = 'dashed', colour = 'grey65', linewidth = .4) +
    geom_point(aes(colour = tissue, size = snvs_per_mb), alpha = .95) +
    scale_colour_manual(values = figure_data$palette,
        breaks = figure_data$tissue_levels[figure_data$tissue_levels %in% d$tissue],
        labels = function(x) unname(figure_data$tissue_labels[x]), name = 'Tissue') +
    scale_size_area(max_size = 10, name = 'Mutation burden\n(SNVs per Mb)') +
    scale_x_continuous(expand = expansion(mult = c(.12, .20))) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25), expand = expansion(mult = c(.04, .08))) +
    guides(colour = guide_legend(order = 1, override.aes = list(size = 3.5, alpha = 1)),
        size = guide_legend(order = 2)) +
    labs(x = 'Age gap z score', y = 'Selection probability', title = figure_data$display_label) +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(legend.position = 'right', legend.title = element_text(size = 10),
        legend.text = element_text(size = 9), legend.key.height = grid::unit(.45, 'cm'),
        plot.title = element_text(size = 12), plot.margin = margin(7, 7, 7, 7))
save_panel(p_scatter, 'a', 7, 5.2)

#%% ------------------------ 2. SPA fitted activities (not per-SNV assignments)
activities <- as.data.table(figure_data$activities)
activities[, `:=`(tissue = factor(tissue, levels = rev(figure_data$signature_tissue_order)),
    signature = factor(signature, levels = figure_data$signature_order))]
p_signature <- ggplot(activities[count > 0], aes(percent, tissue, fill = signature)) +
    geom_col(width = .7, colour = NA, position = position_stack(reverse = TRUE), show.legend = TRUE) +
    scale_fill_manual(values = figure_data$signature_colours, drop = FALSE, name = NULL) +
    scale_x_continuous(limits = c(0, 100), oob = scales::oob_keep,
        breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(labels = figure_data$tissue_labels) +
    labs(x = 'Signature contribution (%)', y = NULL) +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(legend.position = 'right', legend.text = element_text(size = 9), axis.text.y = element_text(size = 9))
save_panel(p_signature, 'b', 6, 4.2)
