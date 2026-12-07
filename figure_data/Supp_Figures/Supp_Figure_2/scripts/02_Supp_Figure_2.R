#!/usr/bin/env Rscript
# Supplementary Figure 2: sequencing and donor-specific assembly quality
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
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_2.rds'))
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_2', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. Short-read QC, panels a-f
short <- as.data.table(figure_data$sequencing$short)
long <- as.data.table(figure_data$sequencing$long)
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
save_panel(hist_qc(short, 'Mean_Coverage', 'Mean coverage (×)', c(200, 500)), 'a', 4.2, 3.4)
p_long <- ggplot(long[is.finite(Coverage) & is.finite(HiFi_Read_Length_N50_kb)],
    aes(Coverage, HiFi_Read_Length_N50_kb)) +
    geom_point(colour = 'grey30', size = 1.5) +
    labs(x = 'Sequencing coverage (×)', y = 'Read length N50 (kb)') +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, NA)) + qc_theme
save_panel(p_long, 'b', 3.4, 3.8)
#%% ------------------------ 1. Final assembly plotting tables
for (name in names(figure_data$assembly)) {
    value <- figure_data$assembly[[name]]
    if (is.data.frame(value)) value <- as.data.table(value)
    assign(name, value)
}
assembly_source_colours <- c('GTOP-DSA' = '#AF6D4B', 'HPRC-DSA' = '#789F8A', 'GRCh38' = '#75A3C5')
contig_source_colours <- c('GTOP-DSA' = '#CF928F', 'HPRC-DSA' = '#BC9CC1', 'GRCh38' = '#8090B4')
dsa_reference_colours <- contig_source_colours[c('GTOP-DSA', 'GRCh38')]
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


#%% ------------------------ 3. BUSCO and composition display labels
p_compleasm_length <- p_compleasm_length + labs(y = 'Percentage of BUSCO genes (%)') +
    scale_fill_manual(values = c(S = '#4E79A7', D = '#59A14F', F = '#E15759', I = '#F28E2B', M = '#B07AA1'),
        labels = c(S = 'S', D = 'D', F = 'F1', I = 'F2', M = 'M'))
p_unique_composition <- p_unique_composition +
    guides(fill = guide_legend(ncol = 5, byrow = FALSE)) +
    labs(y = 'Repeat composition of\nDSA unique regions (%)') +
    theme(legend.position = 'bottom', axis.text.x = element_text(angle = 0))
#%% ------------------------ 4. Paired coverage variability, panel j
# Match the updated assembly/nonT2T coverage SD plot; DSA averages Hap1/Hap2.
coverage_reference_colours <- c('GTOP-DSA' = '#af6d4b', 'GRCh38' = '#76a6ce')
p_coverage_sd <- ggplot(coverage_dsa_grch38,
    aes(x = source, y = value, fill = source)) +
    geom_line(aes(group = sample_id), colour = 'grey70', linewidth = .25, alpha = .45) +
    geom_boxplot(width = .55, outlier.shape = NA, linewidth = .45, alpha = .75) +
    geom_point(aes(colour = source), shape = 16, size = 1.2,
        position = position_jitter(width = .10, height = 0, seed = 1)) +
    scale_fill_manual(values = coverage_reference_colours, guide = 'none') +
    scale_colour_manual(values = coverage_reference_colours, guide = 'none') +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .22))) +
    labs(x = NULL, y = 'Standard deviation of coverage') +
    theme_classic(base_size = 12) +
    theme(axis.text = element_text(colour = 'black'),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = 'none')
p_coverage_sd <- add_significance_annotations(p_coverage_sd, coverage_significance,
    max(coverage_dsa_grch38$value) * 1.10)
#%% ------------------------ 5. Assembly panels in the v13 order, c-h
panel_plots <- list(c = p_contig, d = p_inspector_qv, e = p_compleasm_length,
    f = p_gapless_rate, g = p_perfect_mapping_rate, h = p_coverage_sd)
sizes <- list(c = c(7.2, 5.4), d = c(4.2, 4.2), e = c(5.8, 4.2),
    f = c(5.2, 4.2), g = c(5.2, 4.2), h = c(4, 4.2))
for (letter in names(panel_plots)) save_panel(panel_plots[[letter]] +
    theme(text = element_text(family = plot_family)), letter, sizes[[letter]][1], sizes[[letter]][2])
#%% ------------------------ 1. Contig curves, panel a
curve <- as.data.table(figure_data$near_t2t$curve)
p <- ggplot(curve, aes(cumulative_gb, contig_mb, group = assembly,
    colour = source, linetype = haplotype)) +
    geom_step(linewidth = .6, direction = 'vh') +
    geom_hline(yintercept = figure_data$near_t2t$mean_n50_mb, linetype = 'dashed',
        colour = 'black', linewidth = .45) +
    annotate('label', x = 3.1, y = figure_data$near_t2t$mean_n50_mb,
        label = sprintf('This study: %.2f Mb', figure_data$near_t2t$mean_n50_mb),
        hjust = 1, vjust = 1.5, size = 3, family = plot_family,
        linewidth = 0, label.padding = grid::unit(.1, 'lines')) +
    scale_colour_manual(values = figure_data$near_t2t$colours) +
    scale_linetype_manual(values = c(reference = 'solid',hap1 = 'solid',hap2 = 'dashed'),
        breaks = c('hap1','hap2'), labels = c('Hap1','Hap2')) +
    scale_x_continuous(breaks = seq(0, 3, .5), expand = expansion(mult = c(0, .02))) +
    scale_y_continuous(expand = expansion(mult = c(0, .05))) +
    labs(x = 'Cumulative assembly\nlength (Gb)', y = 'Contig length (Mb)',
        colour = NULL, linetype = NULL) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE, order = 1),
        linetype = guide_legend(nrow = 1, order = 2)) +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(legend.position = 'bottom', legend.box = 'vertical', legend.text = element_text(size = 9),
        legend.key.width = grid::unit(.35, 'cm'))
save_panel(p, 'i', 3, 4.2)

#%% ------------------------ 2. T2T contig/scaffold counts, panel b
d <- as.data.table(figure_data$near_t2t$completion)
d[, group := factor(group, levels = c('CHM13','This study','SMaHT'))]
p <- ggplot(d, aes(group, mean_t2t_scaffolds, fill = group)) +
    geom_col(width = .65, colour = NA) +
    geom_errorbar(aes(ymin = pmax(0, mean_t2t_scaffolds - sd_t2t_scaffolds),
        ymax = mean_t2t_scaffolds + sd_t2t_scaffolds), width = .18, na.rm = TRUE) +
    scale_fill_manual(values = c(CHM13 = '#247E87','This study' = '#CF928F',SMaHT = '#BC9CC1'),
        guide = 'none') +
    scale_y_continuous(expand = expansion(mult = c(0, .08))) +
    labs(x = NULL, y = '# T2T contigs or scaffolds') +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
save_panel(p, 'j', 3, 3.5)

Sys.chmod(c(image_dir, list.files(image_dir, pattern = '[.]pdf$', full.names = TRUE)), '0755')
