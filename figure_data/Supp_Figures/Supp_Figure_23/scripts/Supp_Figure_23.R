#!/usr/bin/env Rscript
# Supplementary Figure 23a: total SNV count versus chronological age.
# One final plotting input; preserve the source layers and saved statistics.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_23.rds'))
# 本目录惯例：脚本在 scripts/，输入在 input/，输出到包根
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
burden_labels <- c(total = 'Total SNV count')

#%% ------------------------ 1. Original annotation formatter and plotting layers
format_burden_p_annotation <- function(values) {
    vapply(values, function(p) {
        if (is.na(p)) return('""')
        if (p < 1e-300) return("italic(p) < 10^{-300}")
        if (p < 0.001) {
            exponent <- floor(log10(p))
            return(sprintf("italic(p) == %.1f %%*%% 10^{%d}",
                p / 10^exponent, exponent))
        }
        sprintf('italic(p) == "%.3f"', p)
    }, character(1))
}

make_burden_age_plot <- function(data, statistics, predictions, colours, tissue_order) {
    labels <- copy(statistics)
    labels[, effect_annotation := ifelse(status == "ok",
        encodeString(sprintf("Pearson r = %.2f", pearson_r), quote = '"'),
        encodeString(paste0("Not tested: ", gsub("_", " ", status)), quote = '"'))]
    labels[, p_annotation := format_burden_p_annotation(p_value)]
    data <- copy(data)
    trends <- copy(predictions)
    # Only the confidence band is clipped at zero, not the facet's automatic range.
    trends[, lower_value := pmax(0, lower_value)]
    tissues <- tissue_order$tissue_group
    facet_labels <- setNames(sprintf("%s (%d/%d)", labels$tissue_display,
        labels$n_samples, labels$n_donors), labels$tissue_group)
    for (layer_data in list(data, labels, trends)) {
        set(layer_data, j = "tissue_group",
            value = factor(layer_data$tissue_group, levels = tissues))
    }
    ggplot(data, aes(age, log10_count_plus1)) +
        geom_ribbon(data = trends, aes(x = age, ymin = lower_value, ymax = upper_value),
            inherit.aes = FALSE, fill = "grey75", alpha = 0.4) +
        geom_line(data = trends, aes(x = age, y = fitted_value),
            inherit.aes = FALSE, colour = "grey25", linewidth = 0.65) +
        geom_point(aes(colour = tissue_group), size = 1.9, alpha = 1) +
        geom_text(data = labels, aes(x = -Inf, y = Inf, label = effect_annotation),
            inherit.aes = FALSE, hjust = -0.03, vjust = 1.6, parse = TRUE,
            family = plot_family, size = 3.1) +
        geom_text(data = labels, aes(x = -Inf, y = Inf, label = p_annotation),
            inherit.aes = FALSE, hjust = -0.03, vjust = 3.0, parse = TRUE,
            family = plot_family, size = 3.1) +
        scale_colour_manual(values = colours, guide = "none") +
        scale_x_continuous(breaks = seq(0, 120, 10),
            expand = expansion(mult = c(0.06, 0.08))) +
        scale_y_continuous(expand = expansion(mult = c(0.06, 0.40))) +
        facet_wrap(~tissue_group, scales = "free_y", ncol = 3,
            labeller = as_labeller(facet_labels)) +
        labs(x = "Chronological age (y)", y = expression(log[10]*"(SNV count + 1)"),
             title = unname(burden_labels[unique(data$burden_class)])) +
        theme_bw(base_size = 11, base_family = plot_family) +
        theme(panel.grid = element_blank(),
              panel.border = element_rect(colour = "grey25", linewidth = 0.5),
              strip.background = element_rect(fill = "white", colour = "grey25", linewidth = 0.5),
              strip.text = element_text(size = 10, margin = margin(5, 2, 5, 2)),
              axis.text = element_text(colour = "black"),
              plot.title = element_text(size = 12, margin = margin(b = 9)),
              panel.spacing.x = grid::unit(0.25, "lines"),
              panel.spacing.y = grid::unit(0.4, "lines"))
}


#%% ------------------------ 2. Export panel a from the saved final data
points <- as.data.table(figure_data$points)
statistics <- as.data.table(figure_data$statistics)
predictions <- as.data.table(figure_data$predictions)
tissue_order <- as.data.table(figure_data$tissue_order)
stopifnot(nrow(points) == sum(statistics$n_samples),
    all(points$burden_class == 'total'),
    all(statistics$burden_class == 'total'),
    !anyNA(figure_data$tissue_colours[tissue_order$tissue_group]))
plot <- make_burden_age_plot(points, statistics, predictions,
    figure_data$tissue_colours, tissue_order)
ggsave(file.path(image_dir, 'Supp_Figure_23a.pdf'), plot,
    width = figure_data$width, height = figure_data$height, units = 'in',
    device = grDevices::pdf, family = plot_family, useDingbats = FALSE)
