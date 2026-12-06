#!/usr/bin/env Rscript
# Extended Data Figure 1: assembly assessment (manuscript panel mapping)
# One final plotting input; historical analyses are not executed.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Extended_Figure1.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Extended_Figure1', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE, limitsize = FALSE)
}

#%% ------------------------ 1. Final assembly plotting tables
for (name in names(figure_data)) {
    value <- figure_data[[name]]
    if (is.data.frame(value)) value <- as.data.table(value)
    assign(name, value)
}
assembly_source_colours <- c('GTOP-DSA' = '#AF6D4B', 'HPRC-DSA' = '#789F8A', 'GRCh38' = '#75A3C5')
contig_source_colours <- assembly_source_colours
dsa_reference_colours <- assembly_source_colours[c('GTOP-DSA', 'GRCh38')]
two_bar_positions <- c('GTOP-DSA' = 1.15, 'HPRC-DSA' = 1.85)
two_bar_x_scale <- scale_x_continuous(limits = c(.4, 2.6),
    breaks = unname(two_bar_positions), labels = names(two_bar_positions), expand = expansion(mult = 0))

#%% ------------------------ 2. Full source plotting functions and layers
add_significance_annotations <- function(plot_object, test_results, y_positions) {
    annotation_data <- copy(test_results)
    annotation_data[, `:=`(y_position, y_positions)]
    annotation_data[, `:=`(display_label, if ("test_label" %in% names(annotation_data)) {
        test_label
    }
    else {
        significance
    })]
    plot_object + geom_segment(data = annotation_data, aes(x = x_start, xend = x_end, y = y_position, 
        yend = y_position), inherit.aes = FALSE, linewidth = 0.35) + geom_text(data = annotation_data, 
        aes(x = (x_start + x_end)/2, y = y_position, label = display_label), inherit.aes = FALSE, vjust = -0.25, 
        size = 3)
}
make_inspector_barplot <- function(data, y_variable, y_label, percent_axis = FALSE) {
    plot_summary <- data[, .(mean_value = mean(get(y_variable)), sd_value = sd(get(y_variable))), by = source]
    plot_summary[, `:=`(x_position, unname(two_bar_positions[as.character(source)]))]
    plot_object <- ggplot(plot_summary, aes(x = x_position, y = mean_value, fill = source)) + geom_col(width = 0.55, 
        colour = NA) + geom_errorbar(aes(ymin = mean_value - sd_value, ymax = mean_value + sd_value), 
        width = 0.18, colour = "#4D4D4D", linewidth = 0.5) + scale_fill_manual(values = assembly_source_colours, 
        guide = "none") + two_bar_x_scale + labs(x = NULL, y = y_label) + theme_classic(base_size = 12) + 
        theme(axis.text = element_text(colour = "black"), axis.text.x = element_text(angle = 45, hjust = 1, 
            vjust = 1))
    if (percent_axis) {
        plot_object <- plot_object + scale_y_continuous(breaks = seq(90, 100, by = 2), expand = expansion(mult = c(0, 
            0.04))) + coord_cartesian(ylim = c(90, 100))
    }
    else {
        plot_object <- plot_object + scale_y_continuous(expand = expansion(mult = c(0, 0.08)))
    }
    plot_object
}
p_inspector_qv <- make_inspector_barplot(inspector_qv_mapping, "QV", "Quality value")
p_inspector_mapping_rate <- make_inspector_barplot(inspector_qv_mapping, "mapping_rate", "Read mapping rate (%)", 
    percent_axis = TRUE)
p_coverage_sd <- ggplot(coverage_dsa_grch38, aes(x = source, y = value, fill = source)) + geom_line(aes(group = sample_id), 
    colour = "grey70", linewidth = 0.25, alpha = 0.45) + geom_boxplot(width = 0.55, outlier.shape = NA, 
    linewidth = 0.45, alpha = 0.75) + geom_point(aes(colour = source), shape = 16, size = 1.2, position = position_jitter(width = 0.1, 
    height = 0, seed = 1)) + scale_fill_manual(values = dsa_reference_colours, guide = "none") + scale_colour_manual(values = dsa_reference_colours, 
    guide = "none") + scale_y_continuous(expand = expansion(mult = c(0.03, 0.22))) + labs(x = NULL, y = "Standard deviation of coverage") + 
    theme_classic(base_size = 12) + theme(axis.text = element_text(colour = "black"), axis.text.x = element_text(angle = 45, 
    hjust = 1, vjust = 1), legend.position = "none")
p_coverage_sd <- add_significance_annotations(p_coverage_sd, coverage_significance, max(coverage_dsa_grch38$value) * 
    1.1)
make_mapping_rate_boxplot <- function(y_label, metric_name) {
    panel_data <- mapping_plot_data[metric == metric_name]
    panel_significance <- mapping_significance[metric == metric_name]
    plot_object <- ggplot(panel_data, aes(x = source, y = value, fill = source)) + geom_line(aes(group = sample_id), 
        colour = "grey70", linewidth = 0.25, alpha = 0.45) + geom_boxplot(width = 0.55, outlier.shape = NA, 
        linewidth = 0.45, alpha = 0.75) + geom_point(aes(colour = source), shape = 16, size = 1.2, position = position_jitter(width = 0.1, 
        height = 0, seed = 1)) + scale_fill_manual(values = dsa_reference_colours, guide = "none") + 
        scale_colour_manual(values = dsa_reference_colours, guide = "none") + scale_y_continuous(expand = expansion(mult = c(0.04, 
        0.2))) + labs(x = NULL, y = y_label) + theme_classic(base_size = 12) + theme(axis.text = element_text(colour = "black"), 
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
    add_significance_annotations(plot_object, panel_significance, max(panel_data$value) * 1.04)
}
p_gapless_rate <- make_mapping_rate_boxplot("Gapless mapping rate (%)", "gapless_rate")
p_perfect_mapping_rate <- make_mapping_rate_boxplot("Perfect mapping rate (%)", "perfectly_mapped_rate")
p_properly_paired_rate <- make_mapping_rate_boxplot("Properly paired rate (%)", "properly_paired_rate")
p_contig <- ggplot(contig_curve_plot_data, aes(x = cumulative_gb, y = contig_mb, group = assembly, colour = source, 
    linewidth = source)) + geom_step(na.rm = TRUE) + geom_hline(yintercept = hprc_mean_n50, colour = unname(contig_source_colours["HPRC-DSA"]), 
    linetype = "dashed", linewidth = 0.8) + annotate("text", x = 3.15, y = hprc_mean_n50, label = sprintf("HPRC mean N50: %.1f Mb", 
    hprc_mean_n50), colour = unname(contig_source_colours["HPRC-DSA"]), hjust = 1, vjust = -0.45, size = 3) + 
    geom_text(data = plot_n50_region, aes(x = xmax, y = ymax, label = n50_label), inherit.aes = FALSE, 
        colour = "black", hjust = 1.05, vjust = -0.4, size = 2.7, show.legend = FALSE) + coord_cartesian(xlim = c(0, 
    3.2), ylim = c(0, NA)) + scale_x_continuous(breaks = seq(0, 3, by = 0.5)) + scale_colour_manual(values = contig_source_colours) + 
    scale_linewidth_manual(values = c(`GTOP-DSA` = 0.3, GRCh38 = 1.1)) + geom_rect(data = plot_n50_region, 
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = ymax), inherit.aes = FALSE, fill = "#C2A5CF", alpha = 0.5, 
    colour = NA, show.legend = FALSE) + labs(x = "Cumulative coverage (Gb)", y = "Contig length (Mb)", 
    colour = "", linewidth = "") + theme_classic(base_size = 12) + theme(axis.text = element_text(colour = "black"), 
    legend.position = "right")
p_compleasm_length <- ggplot(compleasm_long, aes(x = x_position, y = percent, fill = compleasm_class)) + 
    geom_col(width = 0.68, position = position_stack(reverse = TRUE)) + scale_fill_manual(values = c(S = "#4E79A7", 
    D = "#59A14F", F = "#E15759", I = "#F28E2B", M = "#B07AA1"), labels = c(S = "Single Copy Complete Genes", 
    D = "Duplicated Complete Genes", F = "Fragmented Genes, subclass 1", I = "Fragmented Genes, subclass 2", 
    M = "Missing Genes")) + guides(fill = guide_legend(ncol = 1)) + scale_x_continuous(breaks = group_axis$x_position, 
    labels = as.character(group_axis$plot_group), expand = expansion(add = c(0.5, 0.5))) + scale_y_continuous(breaks = seq(0, 
    100, by = 20), expand = expansion(mult = c(0, 0))) + coord_cartesian(ylim = c(0, 100)) + labs(x = NULL, 
    y = "BUSCO genes (%)", fill = NULL) + theme_classic(base_size = 12) + theme(axis.text = element_text(colour = "black"), 
    axis.text.x = element_text(size = 9, angle = 45, hjust = 1, vjust = 1), axis.ticks.x = element_blank(), 
    legend.position = "right")
p_unique_region_length <- ggplot(unique_genome_fraction_summary, aes(x = x_position, y = mean_unique_region_length_mb, 
    fill = source)) + geom_col(width = 0.55, colour = NA) + geom_errorbar(aes(ymin = unique_length_lower, 
    ymax = unique_length_upper), width = 0.18, colour = "#4D4D4D", linewidth = 0.5) + scale_fill_manual(values = assembly_source_colours, 
    guide = "none") + labs(x = NULL, y = "Length of GTOP-DSA unique regions (Mb)") + two_bar_x_scale + 
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) + theme_classic(base_size = 12) + theme(axis.text = element_text(colour = "black"), 
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
p_genome_fraction <- ggplot(unique_genome_fraction_summary, aes(x = x_position, y = mean_genome_fraction, 
    fill = source)) + geom_col(width = 0.55, colour = NA) + geom_errorbar(aes(ymin = genome_fraction_lower, 
    ymax = genome_fraction_upper), width = 0.18, colour = "#4D4D4D", linewidth = 0.5) + scale_fill_manual(values = assembly_source_colours, 
    guide = "none") + two_bar_x_scale + labs(x = NULL, y = "Genome fraction (%)") + scale_y_continuous(breaks = seq(90, 
    100, by = 2), expand = expansion(mult = c(0, 0.02))) + coord_cartesian(ylim = c(90, 100)) + theme_classic(base_size = 12) + 
    theme(axis.text = element_text(colour = "black"), axis.text.x = element_text(angle = 45, hjust = 1, 
        vjust = 1))
p_unique_composition <- ggplot(unique_composition_long, aes(x = x_position, y = percent, fill = region_type)) + 
    geom_col(width = 1, position = position_stack(reverse = TRUE)) + scale_fill_manual(values = c(Non_repeat = "#E15759", 
    segmental_duplication = "#F28E2B", Satellite = "#4E79A7", Simple_repeat = "#76B7B2", LINE = "#59A14F", 
    SINE = "#EDC948", LTR = "#B07AA1", DNA = "#C4598A", Unclassified = "#9C755F", Low_complexity = "#7F8080"), 
    labels = c(Non_repeat = "Non-repeat", segmental_duplication = "Segmental duplication", Satellite = "Satellite", 
        Simple_repeat = "Simple repeat", LINE = "LINE", SINE = "SINE", LTR = "LTR", DNA = "DNA", Unclassified = "Unclassified", 
        Low_complexity = "Low complexity")) + guides(fill = guide_legend(ncol = 1)) + scale_x_continuous(breaks = composition_group_axis$x_position, 
    labels = as.character(composition_group_axis$plot_group), expand = expansion(mult = c(0.005, 0.005))) + 
    scale_y_continuous(breaks = seq(0, 100, by = 20), expand = expansion(mult = c(0, 0))) + coord_cartesian(ylim = c(0, 
    100)) + labs(x = NULL, y = "Repeat composition of GTOP-DSA unique\n regions (vs. GRCh38) (%)", fill = NULL) + 
    theme_classic(base_size = 12) + theme(axis.text = element_text(colour = "black"), axis.text.x = element_text(angle = 45, 
    hjust = 1, vjust = 1), axis.ticks.x = element_blank(), legend.position = "right")


#%% ------------------------ 3. Manuscript contig overlay and display labels
# Keep the original step curves; replace the analysis-only half-genome shade
# and median text with the two mean-N50 reference annotations shown in the PNG.
p_contig <- ggplot(contig_curve_plot_data,
    aes(cumulative_gb, contig_mb, group = assembly, colour = source, linewidth = source)) +
    geom_step(na.rm = TRUE) +
    geom_hline(yintercept = c(gtop_mean_n50, hprc_mean_n50),
        colour = 'black', linetype = 'dashed', linewidth = .4) +
    annotate('text', x = 2.85, y = gtop_mean_n50,
        label = sprintf('GTOP average N50:\n%.1f Mb', gtop_mean_n50), hjust = .5, vjust = -.4,
        size = 3.2, family = plot_family) +
    annotate('text', x = .6, y = hprc_mean_n50,
        label = sprintf('HPRC average N50:\n%.1f Mb', hprc_mean_n50), hjust = .5, vjust = 1.25,
        size = 3.2, family = plot_family) +
    coord_cartesian(xlim = c(0, 3.2), ylim = c(0, NA)) +
    scale_x_continuous(breaks = seq(0, 3, .5)) +
    scale_colour_manual(values = contig_source_colours) +
    scale_linewidth_manual(values = c('GTOP-DSA' = .3, 'GRCh38' = 1.1), guide = 'none') +
    labs(x = 'Cumulative coverage (Gb)', y = 'Contig length (Mb)', colour = NULL) +
    theme_classic(base_size = 12, base_family = plot_family) +
    theme(axis.text = element_text(colour = 'black'), legend.position = c(.77, .85))
p_compleasm_length <- p_compleasm_length + labs(y = 'Percentage of BUSCO genes (%)') +
    scale_fill_manual(values = c(S = '#4E79A7', D = '#59A14F', F = '#E15759', I = '#F28E2B', M = '#B07AA1'),
        labels = c(S = 'S', D = 'D', F = 'F1', I = 'F2', M = 'M'))
p_unique_composition <- p_unique_composition +
    guides(fill = guide_legend(ncol = 5, byrow = FALSE)) +
    labs(y = 'Repeat composition of\nDSA unique regions (%)') +
    theme(legend.position = 'bottom', axis.text.x = element_text(angle = 0))
panel_plots <- list(a = p_contig, b = p_inspector_qv, c = p_inspector_mapping_rate,
    d = p_compleasm_length, e = p_genome_fraction, f = p_unique_region_length,
    g = p_unique_composition, h = p_gapless_rate, i = p_perfect_mapping_rate, j = p_coverage_sd)
sizes <- list(a = c(7.2, 5.4), b = c(4.2, 4.2), c = c(4.2, 4.2), d = c(5.8, 4.2),
    e = c(4.2, 4.2), f = c(4.2, 4.2), g = c(12, 4.2), h = c(4.2, 4.2), i = c(4.2, 4.2), j = c(4.2, 4.2))
for (letter in names(panel_plots)) save_panel(panel_plots[[letter]] +
    theme(text = element_text(family = plot_family)), letter, sizes[[letter]][1], sizes[[letter]][2])
