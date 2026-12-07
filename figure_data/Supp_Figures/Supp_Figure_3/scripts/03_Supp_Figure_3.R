#!/usr/bin/env Rscript
# Supplementary Figure 3: blood HiFi support (panel d)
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
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_3.rds'))
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_3', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. Saved cumulative HiFi ALT-read support
draw_support <- function(summary) {
    stopifnot(plot_family %in% names(grDevices::pdfFonts()))
    plot_colours <- c(Whole_Blood = "#000000")
    plot_data <- copy(summary)
    stopifnot(setequal(plot_data$minimum_hifi_alt_reads, 1:2))
    plot_data[, threshold := factor(minimum_hifi_alt_reads, levels = 1:2)]
    p <- ggplot(plot_data, aes(threshold, supported_percent, fill = tissue)) +
        geom_col(width = 0.65, colour = NA) +
        scale_fill_manual(values = plot_colours, guide = "none") +
        scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                           expand = expansion(mult = c(0, 0.02))) +
        labs(x = "Minimum HiFi ALT read count", y = "Supported mutations (%)") +
        theme_classic(base_size = 11, base_family = plot_family)
    ggsave(file.path(image_dir, "Supp_Figure_3d.pdf"),
           p, width = 3.4, height = 3.1, units = "in", device = grDevices::pdf,
           family = plot_family, useDingbats = FALSE)
}


draw_support(as.data.table(figure_data$hifi))
Sys.chmod(c(image_dir, list.files(image_dir, pattern = '[.]pdf$', full.names = TRUE)), '0755')
