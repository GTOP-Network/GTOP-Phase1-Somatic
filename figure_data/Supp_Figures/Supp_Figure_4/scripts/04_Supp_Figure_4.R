#!/usr/bin/env Rscript
# Supplementary Figure 4: near-T2T validation (panel d)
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
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_4.rds'))
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_4', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. Rebuild the source donut and callout layers
make_validation_donut <- function(panel_counts, filename) {
    counts <- as.data.table(copy(panel_counts))
    counts[, category := factor(category, levels = c('unflagged_not_alt',
        'unflagged_ref_alt', 'misassembly', 'unmapped'))]
    setorder(counts, category)
    # GTOP Figure_2 coding colours; brighter hues for the baseline donut.
    donut_colours <- c(unflagged_not_alt = "#16a085",
                       unflagged_ref_alt = "#f39c12",
                       misassembly = "#c0392b", unmapped = "#bdbdbd")
    # Preserve slice order and centre the small slices on the right.
    counts[, end := cumsum(n) / sum(n) * 2 * pi]
    counts[, start := shift(end, fill = 0)]
    ring <- rbindlist(lapply(seq_len(nrow(counts)), function(i) {
        angle <- seq(-counts$start[i], -counts$end[i], length.out = 400) + pi / 2 - 0.16
        data.table(category = counts$category[i],
                   x = c(sin(angle), 0.372 * sin(rev(angle))),
                   y = c(cos(angle), 0.372 * cos(rev(angle))))
    }))
    annotations <- copy(counts)
    annotations[, angle := -(start + end) / 2 + pi / 2 - 0.16]
    annotations[category == "unflagged_not_alt", angle := -pi / 2]
    annotations[, `:=`(x = sin(angle), y = cos(angle))]
    label_y <- c(unflagged_not_alt = -0.25, unflagged_ref_alt = -0.45,
                 misassembly = 0.1, unmapped = 0.65)
    annotations[, `:=`(label_y = unname(label_y[as.character(category)]),
                       label_x = ifelse(category == "unflagged_not_alt", -1.38, 1.38),
                       elbow_x = ifelse(category == "unflagged_not_alt", -1.22, 1.22),
                       hjust = ifelse(category == "unflagged_not_alt", 1, 0))]
    annotations[, outer_x := ifelse(category == "unflagged_not_alt", -1.08, 1.08)]
    annotations[, outer_y := y]
    figure <- ggplot() +
        geom_polygon(data = ring, aes(x, y, fill = category, group = category),
                     colour = NA) +
        geom_segment(data = annotations,
                     aes(x = x, y = y, xend = outer_x, yend = outer_y),
                     colour = "#666666", linewidth = 0.3) +
        geom_segment(data = annotations,
                     aes(x = outer_x, y = outer_y, xend = elbow_x, yend = label_y),
                     colour = "#666666", linewidth = 0.3) +
        geom_segment(data = annotations,
                     aes(x = elbow_x, y = label_y, xend = label_x, yend = label_y),
                     colour = "#666666", linewidth = 0.3) +
        geom_text(data = annotations,
                  aes(x = label_x, y = label_y, label = label, hjust = hjust),
                  family = plot_family, size = 3.5,
                  nudge_x = 0) +
        scale_fill_manual(values = donut_colours, guide = "none") +
        coord_fixed(xlim = c(-2.0, 3.55), ylim = c(-1.15, 1.3), clip = "off") +
        theme_void(base_size = 11, base_family = plot_family) +
        theme(plot.margin = margin(8, 10, 8, 10))
    ggsave(file.path(image_dir, filename), figure, width = 7, height = 3.6,
        units = 'in', device = grDevices::pdf, family = plot_family,
        useDingbats = FALSE, bg = 'white')
}

#%% ------------------------ 2. Final panel without a separate ALT=REF class
# Merge the four ALT matches into Other; retain all 152 donor-variants.
merged_counts <- as.data.table(copy(figure_data$pie))
merged_counts[category == 'unflagged_ref_alt', category := 'unflagged_not_alt']
merged_counts <- merged_counts[, .(n = sum(n)), by = category]
merged_counts[, `:=`(total = sum(n), percent = 100 * n / sum(n))]
merged_counts[, label := c(unflagged_not_alt = 'Other',
    misassembly = 'Misassembly region', unmapped = "Can't liftover")[category]]
stopifnot(sum(merged_counts$n) == sum(figure_data$pie$n),
    !any(merged_counts$category == 'unflagged_ref_alt'))
make_validation_donut(merged_counts, 'Supp_Figure_4d.pdf')
Sys.chmod(c(image_dir, list.files(image_dir, pattern = '[.]pdf$', full.names = TRUE)), '0755')
