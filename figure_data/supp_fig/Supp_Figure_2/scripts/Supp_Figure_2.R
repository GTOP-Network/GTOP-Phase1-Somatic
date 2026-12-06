#!/usr/bin/env Rscript
# Supplementary Figure 2: short-read and long-read sequencing QC
# Final plotting data only; no upstream analysis is run.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_2.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_2', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. Short-read QC, panels a-g
short <- as.data.table(figure_data$short)
long <- as.data.table(figure_data$long)
qc_theme <- theme_classic(base_size = 11, base_family = plot_family) +
    theme(axis.text = element_text(colour = 'black'))
box_qc <- function(variable, label, percent = FALSE) {
    p <- ggplot(short[is.finite(get(variable))], aes(x = label, y = .data[[variable]])) +
        geom_boxplot(fill = 'grey70', width = .4, outlier.shape = NA) +
        labs(x = NULL, y = if (percent) 'Value (%)' else 'Value') + qc_theme
    p
}
hist_qc <- function(data, variable, label, limits = NULL, outline = TRUE) {
    p <- ggplot(data[is.finite(get(variable))], aes(x = .data[[variable]])) +
        geom_histogram(bins = 30, fill = 'grey30',
            colour = if (outline) 'white' else NA, linewidth = .3) +
        labs(x = label, y = '# Samples') + qc_theme
    if (!is.null(limits)) p <- p + coord_cartesian(xlim = limits)
    p
}
save_panel(box_qc('Mapping_Rate', 'Mapping rate', TRUE) +
    scale_y_continuous(breaks = c(99.9, 99.95, 100)) +
    coord_cartesian(ylim = c(99.9, 100)), 'a', 2.1, 3.4)
save_panel(box_qc('Median_Quality', 'Median read Q-score') +
    scale_y_continuous(breaks = c(30, 32, 34)) + coord_cartesian(ylim = c(29, 35)),
    'b', 2.1, 3.4)
save_panel(hist_qc(short, 'FREEMIX', 'Estimated contamination level') +
    geom_vline(xintercept = .03, colour = 'black', linetype = '22', linewidth = .8),
    'c', 4.2, 3.4)
save_panel(hist_qc(short, 'Mean_Coverage', 'Mean coverage (×)', c(200, 500)), 'd', 4.2, 3.4)
save_panel(hist_qc(short, 'GC_Content', 'GC content (%)', c(39, 42)), 'e', 4.2, 3.4)
save_panel(hist_qc(short, 'Fold_80', 'Fold-80 base penalty') +
    expand_limits(x = 1.5) + coord_cartesian(xlim = c(1, 1.5)), 'f', 4.2, 3.4)
# The final upstream QC table supplies the actual mean insert size.
save_panel(hist_qc(short, 'Mean_Insert_Size', 'Mean insert size (bp)', c(270, 400)),
    'g', 4.2, 3.4)

#%% ------------------------ 2. Long-read QC, panels h-j
p_h <- ggplot(long[is.finite(Coverage) & is.finite(HiFi_Read_Length_N50_kb)],
    aes(Coverage, HiFi_Read_Length_N50_kb)) +
    geom_point(colour = 'grey30', size = 1.5) +
    labs(x = 'Sequencing coverage (×)', y = 'Read length N50 (kb)') +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, NA)) + qc_theme
p_i <- ggplot(long[is.finite(Median_Q) & is.finite(Mapping_Rate)],
    aes(Median_Q, Mapping_Rate)) +
    geom_point(colour = 'grey30', size = 1.5) +
    labs(x = 'Median read Q-score', y = 'Mapping rate (%)') +
    coord_cartesian(xlim = c(31, 36), ylim = c(99, 100)) + qc_theme
save_panel(p_h, 'h', 3.4, 3.8)
save_panel(p_i, 'i', 3.4, 3.8)
p_j <- ggplot(long[is.finite(GC)], aes(GC)) +
    geom_histogram(binwidth = 1, fill = 'grey30', colour = NA) +
    labs(x = 'GC content (%)', y = '# Samples') + qc_theme +
    coord_cartesian(xlim = c(30, 50))
save_panel(p_j, 'j', 3.4, 3.8)
