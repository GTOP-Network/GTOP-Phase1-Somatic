#!/usr/bin/env Rscript
# Supplementary Figure 1: genotype PCA and ancestry proportions
# Final plotting data only; no upstream analysis is run.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(scales)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
# figure_data packaging: resolve script path, then use the figure directory as output root.
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Supp_Figure_1.rds'))
figure_dir <- project_dir
image_dir <- figure_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Supp_Figure_1', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE)
}

#%% ------------------------ 1. PCA (original ancestry panel a)
pca <- as.data.table(figure_data$pca)
prop_var <- figure_data$prop_var
population_labels <- as.data.table(figure_data$population_labels)
admixture_long <- as.data.table(figure_data$admixture_long)
this_study_label <- bquote("This study (" * italic(n) * " = 68)")
superpopulation_levels <- c("AFR", "AMR", "EAS", "EUR", "SAS", "GTOP")
pca[, superpopulation := factor(superpopulation, levels = superpopulation_levels)]
# Draw GTOP last so its points remain visible above the 1KG samples.
pca <- rbind(
  pca[superpopulation != "GTOP"],
  pca[superpopulation == "GTOP"]
)
reference_superpopulation_colors <- c(
  AFR = "#ED938A", AMR = "#FFD1C6", EAS = "#8DE6FF",
  EUR = "#9CAEE1", SAS = "#B2F1E2"
)
superpopulation_colors <- c(
  reference_superpopulation_colors,
  GTOP = "#E64B35"
)
pca_legend_labels <- as.expression(list(
  "AFR", "AMR", "EAS", "EUR", "SAS", this_study_label
))
p5a <- ggplot(pca, aes(PC1, PC2, colour = superpopulation)) +
  geom_point(size = 1.1) +
  scale_colour_manual(
    values = superpopulation_colors, breaks = superpopulation_levels,
    labels = pca_legend_labels, drop = FALSE
  ) +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * prop_var[1L]),
       y = sprintf("PC2 (%.1f%%)", 100 * prop_var[2L]), colour = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text = element_text(colour = "black"), legend.position = "right")
pca_plot_width <- 5.2 * 1.15
save_panel(p5a, "a", pca_plot_width, 4.0)


#%% ------------------------ 2. ADMIXTURE (original ancestry panel d)
population_axis_labels <- as.expression(lapply(
  as.character(population_labels$population),
  function(x) if (identical(x, "GTOP")) this_study_label else x
))
ancestry_colors <- c(
  "American" = "#F39B7F", "South Asian" = "#91D1C2", "African" = "#873325",
  "European" = "#3D5488", "East Asian" = "#4DBBD5"
)
p5d <- ggplot(admixture_long, aes(sample_index, proportion, fill = ancestry)) +
  geom_col(width = 1, colour = NA) +
  geom_vline(data = population_labels[-.N], aes(xintercept = boundary + 0.5),
             inherit.aes = FALSE, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = ancestry_colors, name = NULL) +
  scale_x_continuous(breaks = population_labels$midpoint,
                     labels = population_axis_labels,
                     expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0))) +
  coord_cartesian(ylim = c(0, 1), expand = FALSE) +
  labs(x = NULL, y = "Ancestry proportion") +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, colour = "black"),
    axis.text.y = element_text(colour = "black"), axis.ticks.x = element_blank(),
    legend.position = "top",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5)
  )
save_panel(p5d, "b", 5.5, 3.6)

