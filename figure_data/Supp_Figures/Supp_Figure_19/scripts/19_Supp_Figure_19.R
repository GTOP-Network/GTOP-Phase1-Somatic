#!/usr/bin/env Rscript
# Supplementary Figure 19: driver enrichment and evidence of selection
# Final plotting data only; no upstream analysis is run.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(dplyr)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
# figure_data packaging: resolve script path, then use the figure directory as output root.
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_19.rds'))
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_19', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. Matched random gene-set enrichment, panel a
perm <- as.data.table(figure_data$permutations)
summary <- as.data.table(figure_data$summary)
plot_data <- data.table(mutation_gene_hits = perm$mutation_gene_hits)
plot_label <- sprintf('Empirical P = %#.3g', summary$empirical_p_variant_gene_hits)
p_a <- ggplot(plot_data, aes(mutation_gene_hits)) +
    geom_histogram(binwidth = 1, boundary = -.5, colour = 'white', linewidth = .3, fill = '#BDBDBD') +
    geom_vline(xintercept = summary$n_observed_driver_variant_gene_hits,
        colour = '#D62728', linetype = 'dashed', linewidth = .8) +
    annotate('text', x = Inf, y = Inf, label = plot_label, hjust = 1.35, vjust = 1.75,
        family = plot_family, size = 3.2) +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    scale_y_continuous(expand = expansion(mult = c(0, .08))) +
    labs(x = '# Deleterious somatic variants\nin cancer driver genes', y = '# Randomizations') +
    theme_classic(base_size = 11, base_family = plot_family) + theme(plot.margin = margin(6, 8, 6, 6))
save_panel(p_a, 'a', 4.5, 3.4)

#%% ------------------------ 2. MOBSTER support by SCIFER class, panel b
# Match source06: unavailable MOBSTER results count as not supported in bars.
d <- as.data.table(figure_data$mobster$plot_data)
stopifnot(all(d$support %in% c('Supported','Not supported')),
    all(abs(d[,sum(percentage),by=scifer_group]$V1-100)<1e-8),
    figure_data$mobster$logistic_test$n_excluded_unavailable == 0L)
d[, `:=`(scifer_group=factor(scifer_group,levels=c('Selection','Non-selection')),
    support=factor(support,levels=c('Supported','Not supported')))]
# Match the support/absence colours used by main Figure 5h.
colours <- c(Supported='#6BA29F','Not supported'='grey80')
make_mobster_support_panel <- function(result, colors, plot_family) {
    d <- result$plot_data
    x_labels <- c(Selection = "Show evidence of selection",
                  `Non-selection` = "No evidence of selection")
    p_label <- sprintf("GLMM P = %.2e", result$logistic_test$p_value)
    ggplot(d, aes(scifer_group, percentage, fill = support)) +
        geom_col(width = 0.62, colour = NA, position = position_stack(reverse = TRUE)) +
        annotate("segment", x = 1, xend = 2, y = 103, yend = 103, linewidth = 0.35) +
        annotate("segment", x = c(1, 2), xend = c(1, 2),
                 y = 100.5, yend = 103, linewidth = 0.35) +
        annotate("text", x = 1.5, y = 109, label = p_label,
                 family = plot_family, size = 3) +
        scale_fill_manual(values = colors[c("Supported", "Not supported")],
                          breaks = c("Supported", "Not supported"),
                          labels = c("MOBSTER support", "not support"), drop = FALSE,
                          na.translate = FALSE) +
        scale_x_discrete(labels = x_labels) +
        scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 25),
                           expand = expansion(mult = c(0, 0))) +
        labs(x = "SCIFER classification", y = "Samples (%)", fill = NULL) +
        theme_classic(base_size = 11, base_family = plot_family) +
        theme(legend.position = "bottom", legend.text = element_text(size = 9),
              axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
              legend.key.width = grid::unit(0.32, "cm"),
              legend.key.height = grid::unit(0.32, "cm"),
              legend.spacing.x = grid::unit(0.10, "cm"),
              plot.margin = margin(7, 7, 7, 7))
}

p_b <- make_mobster_support_panel(list(plot_data=d,
    logistic_test=figure_data$mobster$logistic_test),colours,plot_family)
save_panel(p_b, 'b', 3.01, 3.8)

#%% ------------------------ 3. Deleterious fractions in coding variants, panel c
counts <- as.data.table(figure_data$fraction_counts)
counts[, `:=`(selection_group = factor(selection_group, levels = c('Selection','Other'),
    labels = c('With evidence\nof selection','No evidence\nof selection')),
    gene_set = factor(gene_set, levels = c('Cancer driver genes','Other genes')),
    deleterious_status = factor(deleterious_status, levels = c('Non-deleterious','Deleterious')))]
ann <- as.data.table(figure_data$fraction_tests)
ann[, `:=`(selection_group = factor(selection_group, levels = c('Selection','Other'),
    labels = c('With evidence\nof selection','No evidence\nof selection')),
    label = sprintf('P = %#.3g', p_value))]
p <- ggplot(counts, aes(gene_set, percentage, fill = deleterious_status)) +
    geom_col(width = .65, colour = NA) +
    geom_text(data = ann, aes(x = 1.5, y = 108, label = label),
        inherit.aes = FALSE, family = plot_family, size = 3.2) +
    facet_wrap(~selection_group, nrow = 1) +
    scale_fill_manual(values = c('Deleterious' = '#6BA29F','Non-deleterious' = 'grey80'),
        breaks = c('Deleterious','Non-deleterious'), name = NULL) +
    scale_x_discrete(labels = c('Cancer driver\ngenes','Other genes')) +
    scale_y_continuous(limits = c(0, 116), breaks = seq(0, 100, 25),
        expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = 'Variants (%)') +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(legend.position = 'bottom', strip.background = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
save_panel(p, 'c', 6.2, 4)

#%% ------------------------ 4. Native dNdScv point estimates and 95% CIs, panel d
d <- as.data.table(figure_data$dnds)
d[, gene_set := factor(gene_set, levels = c('All genes','Cancer genes','Other genes'))]
d[, plot_y := 4 - as.integer(gene_set) + fifelse(selection_group == 'Other', .13, -.13)]
p <- ggplot(d, aes(mle, plot_y, colour = selection_group)) +
    geom_vline(xintercept = 1, linetype = 2, colour = 'grey60') +
    geom_segment(aes(x = cilow, xend = cihigh, yend = plot_y), linewidth = .55) +
    geom_point(size = 2.3) +
    scale_x_log10(breaks = c(.5, 1, 2, 5), labels = c('0.5','1','2','5')) +
    scale_y_continuous(breaks = 1:3, labels = c('Other genes','Cancer driver\ngenes','All genes'),
        limits = c(.55, 3.45), expand = expansion(mult = 0)) +
    scale_colour_manual(values = c(Other = '#e7c798',Selection = '#bd5a45'),
        breaks = c('Other','Selection'),
        labels = c('No evidence of selection','With evidence of selection')) +
    coord_cartesian(xlim = c(.4, 5), expand = FALSE) +
    labs(x = 'dN/dS (95% CI)', y = NULL, colour = NULL) +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(legend.position = 'bottom') + guides(colour = guide_legend(ncol = 1))
save_panel(p, 'd', 4.2, 3.6)

# Final output permissions
Sys.chmod(list.files(image_dir, pattern = "[.]pdf$", full.names = TRUE), "0755")
