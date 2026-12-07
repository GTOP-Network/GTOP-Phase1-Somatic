#!/usr/bin/env Rscript
# Supplementary Figure 18: regulatory priority scores and ASE
# Final plotting data only; no upstream analysis is run.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
# figure_data packaging: resolve script path, then use the figure directory as output root.
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_18.rds'))
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_18', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

# Panel a is an author-assembled schematic. Its editable source was not found;
# panel a must be edited in its original illustration source.

#%% ------------------------ 1. TSS-window ASE comparisons, panel b
base <- theme_classic(base_size = 11, base_family = plot_family)
s <- as.data.table(figure_data$tss_summary)
tests <- as.data.table(figure_data$tss_tests)
groups <- c('Score >=4 present', 'Other somatic only')
d <- rbindlist(list(
    s[, .(flank_bp, priority_group, fill_class = priority_group, percentage = 100 * n_significant / n_tested)],
    s[, .(flank_bp, priority_group, fill_class = 'Nonsignificant ASE', percentage = 100 * (n_tested - n_significant) / n_tested)]))
flanks <- c(5000, 10000, 15000, 20000)
d[, `:=`(flank = factor(flank_bp, levels = flanks, labels = paste0(flanks / 1000, ' kb')),
    priority_group = factor(priority_group, levels = groups),
    fill_class = factor(fill_class, levels = c('Nonsignificant ASE', groups)))]
tests[, `:=`(flank = factor(flank_bp, levels = flanks, labels = paste0(flanks / 1000, ' kb')),
    label = sprintf('P = %#.3g', p_value))]
colours <- c('Score >=4 present' = '#6BA29F', 'Other somatic only' = '#6BA29F',
    'Nonsignificant ASE' = 'grey80')
p_d <- ggplot(d, aes(priority_group, percentage, fill = fill_class)) +
    geom_col(width = .57, colour = NA, position = 'stack', na.rm = TRUE) +
    geom_text(data = tests, aes(x = 1.5, y = 107, label = label),
        inherit.aes = FALSE, family = plot_family, size = 3) +
    facet_wrap(~flank, ncol = 4L, drop = FALSE) +
    scale_fill_manual(values = colours, name = NULL, breaks = c(groups[1], 'Nonsignificant ASE'),
        labels = c('Significant', 'Nonsignificant')) +
    guides(fill = guide_legend(nrow = 1L)) +
    scale_x_discrete(labels = c('Prioritized\nvariants', 'Other variants'), drop = FALSE) +
    scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = 'ASE-events (%)') + base +
    theme(legend.position = 'bottom', legend.text = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.background = element_blank(), strip.text = element_text(face = 'bold'),
        panel.spacing = grid::unit(.8, 'lines'))
save_panel(p_d, 'b', 9, 3.9)

# Final output permissions
Sys.chmod(list.files(image_dir, pattern = "[.]pdf$", full.names = TRUE), "0755")
