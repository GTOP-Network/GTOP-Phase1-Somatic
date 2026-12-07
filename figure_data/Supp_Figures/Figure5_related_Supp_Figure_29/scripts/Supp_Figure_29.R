#!/usr/bin/env Rscript
# Supplementary Figure 29: driver enrichment and evidence of selection
# Final plotting data only; no upstream analysis is run.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(dplyr)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_29.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_29', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. Matched random gene-set enrichment, panel a
perm <- as.data.table(figure_data$permutations)
summary <- as.data.table(figure_data$summary)
plot_data <- data.table(mutation_gene_hits = perm$mutation_gene_hits)
plot_label <- sprintf('Empirical P = %.3f', summary$empirical_p_variant_gene_hits)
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

#%% ------------------------ 2. Recurrent-gene dNdScv q values, panel b
gene_res <- as.data.frame(figure_data$dndscv)
plot_df <- gene_res %>%
  filter(
    !is.na(gene_name), !is.na(qallsubs_cv), qallsubs_cv >= 0,
    !is.na(wmis_cv), wmis_cv >= 0
  ) %>%
  mutate(
    neg_log10_q = -log10(pmax(qallsubs_cv, .Machine$double.xmin)),
    significance = if_else(qallsubs_cv < 0.05, "Significant (q < 0.05)", "Not significant"),
    gene_name = factor(gene_name, levels = gene_name[order(neg_log10_q, decreasing = FALSE)])
  )

if (nrow(plot_df) == 0) stop("No valid gene_name and qallsubs_cv values were found.")

p_q <- ggplot(plot_df, aes(x = neg_log10_q, y = gene_name, fill = significance)) +
  geom_col(width = 0.72, colour = NA) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "grey35", linewidth = 0.45) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = c(
    "Significant (q < 0.05)" = "#8C1D40",
    "Not significant" = "#BDBDBD"
  )) +
  labs(x = expression(-log[10](italic(q)~value)), y = "Gene", fill = NULL) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    axis.text.y = element_text(face = "italic"),
    axis.ticks.y = element_blank()
  )


p_q <- p_q + labs(y = NULL) + theme(legend.position = 'none')
save_panel(p_q, 'b', 3, max(3.5, .35 * nrow(plot_df) + 1))

#%% ------------------------ 3. MOBSTER support and SCIFER probabilities, panels c-d
d <- as.data.table(figure_data$mobster$plot_data)
colours <- c(Supported = '#4E79A7', 'Not supported' = '#59A14F', NA_result = '#c9c9c9')
p_c <- ggplot(d, aes(scifer_group, percentage, fill = support)) +
    geom_col(width = .62, colour = NA, position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = colours, breaks = names(colours), labels = c('K>=1', 'K=0', 'Unavailable'), drop = FALSE) +
    scale_x_discrete(labels = c(Selection = 'Show evidence\nof selection',
        'Non-selection' = 'No evidence\nof selection')) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = 'Samples (%)', fill = NULL) +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(legend.position = 'bottom', legend.text = element_text(size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.key.width = grid::unit(.32, 'cm'), legend.key.height = grid::unit(.32, 'cm'),
        legend.spacing.x = grid::unit(.10, 'cm'), plot.margin = margin(7, 7, 7, 7))
save_panel(p_c, 'c', 3.01, 3.8)
d <- as.data.table(figure_data$mobster$box_data)
p_d <- ggplot(d, aes(mobster_group, scifer_selection_probability)) +
    geom_boxplot(width = .58, outlier.shape = NA, linewidth = .4, fill = 'grey80') +
    geom_point(position = position_jitter(width = .12, height = 0, seed = 12345),
        size = .65, alpha = .28, colour = 'black') +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25), expand = expansion(mult = c(.02, .03))) +
    labs(x = 'MOBSTER', y = 'SCIFER selection probability') +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(legend.position = 'none', axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.margin = margin(7, 7, 7, 7))
save_panel(p_d, 'd', 3.01, 3.8)

#%% ------------------------ 4. Three groups of driver evidence, panel e
groups <- c('Coding driver present', 'Regulatory driver only', 'Neither driver')
counts <- as.data.table(figure_data$group_counts)
counts[, joint_driver_group := factor(joint_driver_group, levels = groups)]
d <- melt(counts, id.vars = c('joint_driver_group', 'n_samples'),
    measure.vars = c('n_expanded', 'n_not_expanded'), variable.name = 'status', value.name = 'N')
d[, `:=`(percentage = 100 * N / n_samples,
    status = factor(ifelse(status == 'n_expanded', 'Selected', 'Not selected'), levels = c('Selected', 'Not selected')))]
ann <- as.data.table(figure_data$group_tests)
ann[, `:=`(x = match(target_group, groups), xend = 3,
    y = ifelse(target_group == groups[1L], 119, 109),
    label = c(sprintf('P = %.2e', p_value[1L]), sprintf('P = %.4f', p_value[2L])))]
p_e <- ggplot(d, aes(joint_driver_group, percentage, fill = status)) +
    geom_col(width = .65, colour = NA, position = position_stack(reverse = TRUE)) +
    geom_segment(data = ann, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = .4) +
    geom_segment(data = ann, aes(x = x, xend = x, y = y, yend = y - 2), inherit.aes = FALSE, linewidth = .4) +
    geom_segment(data = ann, aes(x = xend, xend = xend, y = y, yend = y - 2), inherit.aes = FALSE, linewidth = .4) +
    geom_text(data = ann, aes(x = (x + xend) / 2, y = y, label = label),
        inherit.aes = FALSE, vjust = -.5, size = 3.1, family = plot_family) +
    scale_fill_manual(values = c(Selected = '#bd5a45', 'Not selected' = 'gray'),
        labels = c('Show evidence of selection', 'No evidence of selection')) +
    scale_x_discrete(labels = setNames(c('Deleterious', 'Regulatory only', 'Neither'), groups), drop = FALSE) +
    scale_y_continuous(limits = c(0, 128), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = 'Samples (%)', fill = NULL) +
    theme_classic(base_size = 11, base_family = plot_family) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = 'bottom', legend.text = element_text(size = 9)) +
    guides(fill = guide_legend(ncol = 1))
save_panel(p_e, 'e', 3.36, 3.9)
