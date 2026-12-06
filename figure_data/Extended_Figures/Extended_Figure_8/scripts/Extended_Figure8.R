#!/usr/bin/env Rscript
# Extended Data Figure 8: method overlap and donor burden phenotypes
# One final plotting input; historical analyses are not executed.

#%% ------------------------ 0. Packages, input and output
suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(scales)
    library(cowplot)
})
setDTthreads(1L)
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1L])
project_dir <- dirname(dirname(normalizePath(script_file, mustWork = TRUE)))
figure_data <- readRDS(file.path(project_dir, 'input', 'Extended_Figure8.rds'))
image_dir <- project_dir
dir.create(image_dir, recursive = TRUE, showWarnings = FALSE)
plot_family <- 'Helvetica'
stopifnot(plot_family %in% names(grDevices::pdfFonts()))
save_panel <- function(plot, letter, width, height) {
    ggsave(file.path(image_dir, paste0('Extended_Figure8', letter, '.pdf')), plot,
        width = width, height = height, units = 'in', device = grDevices::pdf,
        family = plot_family, useDingbats = FALSE, limitsize = FALSE)
}

#%% ------------------------ 1. Current method intersections (user-selected version)
for (name in names(figure_data$method)) {
    value <- figure_data$method[[name]]
    if (is.data.frame(value)) value <- as.data.table(value)
    assign(name, value)
}
base_family <- plot_family
upset_bar_baseline <- 0.8
p_upset_top <- ggplot(intersections, aes(x = intersection)) +
  geom_rect(aes(xmin = intersection - 0.3, xmax = intersection + 0.3,
                ymin = upset_bar_baseline, ymax = N),
            fill = "grey30") +
  scale_x_continuous(
    breaks = intersections$intersection,
    limits = c(0.5, max(intersections$intersection) + 0.5),
    expand = expansion(mult = 0)
  ) +
  scale_y_log10(
    limits = c(upset_bar_baseline, max(100, intersections$N)),
    breaks = c(1, 10, 100), labels = c("1", "10", "100"),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(y = "# Deleterious somatic variants", x = NULL, tag = NULL) +
  theme_classic(base_size = 12, base_family = base_family) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.margin = margin(6, 6, 0, 120))
p_upset_matrix <- ggplot(intersection_long, aes(x = intersection, y = y)) +
  # Draw inactive dots first so that they remain below connecting lines.
  geom_point(colour = "#D9D9D9", size = 1) +
  geom_segment(data = segments, aes(x = intersection, xend = intersection,
                                    y = ymin, yend = ymax), inherit.aes = FALSE,
               linewidth = 0.55, colour = "black") +
  geom_point(data = intersection_long[hit == TRUE], colour = "black", size = 1) +
  scale_x_continuous(
    breaks = intersections$intersection,
    labels = NULL,
    limits = c(0.5, max(intersections$intersection) + 0.5),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(breaks = seq_along(upset_method_names), labels = rev(upset_method_names)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 12, base_family = base_family) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        plot.margin = margin(0, 6, 6, 120))
p_upset <- p_upset_top / p_upset_matrix + plot_layout(heights = c(2.8, 1.3))
upset_plot_width <- max(7, nrow(intersections) * 0.17 + 2)

save_panel(p_upset, 'a', upset_plot_width, 8)

#%% ------------------------ 2. Donut from the same current deleterious universe
pie <- as.data.table(figure_data$method$pie_data)
p_pie <- ggplot(pie, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = group)) +
    geom_rect(colour = 'white', linewidth = .7) + coord_polar(theta = 'y') + xlim(c(0, 4)) +
    scale_fill_manual(values = c('Found by >=1 of 7 other methods' = '#BD653A',
        'Not found by 7 other methods' = '#82ABC2'), guide = 'none') +
    theme_void(base_size = 12, base_family = plot_family)
not_validated <- 100 * pie[group == 'Not found by 7 other methods', percent]
validated <- 100 * pie[group == 'Found by >=1 of 7 other methods', percent]
p_donut <- cowplot::ggdraw(p_pie) +
    cowplot::draw_label(sprintf('Not validated\n(%.1f%%)', not_validated), x = .5, y = .96,
        vjust = 1, size = 12, fontfamily = plot_family) +
    cowplot::draw_label(sprintf('Validated by other methods\n(%.1f%%)', validated), x = .5, y = .04,
        vjust = 0, size = 12, fontfamily = plot_family)
save_panel(p_donut, 'b', 6, 6)

#%% ------------------------ 3. Saved donor-tissue stacks and phenotype tracks
for (name in names(figure_data$phenotype)) {
    value <- figure_data$phenotype[[name]]
    if (is.data.frame(value)) value <- as.data.table(value)
    assign(name, value)
}
format_tissue_name <- function(x) {
    heart <- c(Heart_Left_Ventricle = 'Heart - ventricle (left)',
        Heart_Right_Ventricle = 'Heart - ventricle (right)',
        Heart_Left_Atrium = 'Heart - atrium (left)', Heart_Right_Atrium = 'Heart - atrium (right)',
        Heart_Mitral_Valve = 'Heart - mitral valve', Heart_Tricuspid_Valve = 'Heart - tricuspid valve')
    result <- gsub('_', ' ', as.character(x), fixed = TRUE)
    result <- paste0(toupper(substr(result, 1, 1)), tolower(substring(result, 2)))
    hit <- x %in% names(heart)
    result[hit] <- unname(heart[x[hit]])
    result
}
donor_labels <- paste("Column", seq_along(plot_order))
x_scale <- scale_x_discrete(limits = plot_order, expand = expansion(add = 0.3))
base_theme <- theme_classic(base_size = 11) + theme(
  plot.margin = margin(2, 6, 2, 6),
  axis.ticks.x = element_blank(),
  panel.grid = element_blank()
)

burden_plot <- ggplot(donor_tissue, aes(plot_column, count, fill = tissue)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = tissue_palette, breaks = tissue_levels, name = "Tissue") +
  x_scale +
  scale_y_continuous("Deleterious variant count", expand = expansion(mult = c(0, 0.05))) +
  base_theme +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank())

tile_theme <- base_theme + theme(
  axis.text.y = element_text(size = 10, colour = "black"),
  axis.ticks.y = element_blank(),
  axis.line = element_blank(), axis.text.x = element_blank(),
  axis.title.x = element_blank(), axis.title.y = element_blank(),
  plot.margin = margin(0, 6, 0, 6)
)
make_tile_plot <- function(column, label, fill_scale, show_donors = FALSE) {
  plot <- ggplot(phenotype, aes(x = plot_column, y = label, fill = .data[[column]])) +
    geom_tile(width = 0.95, height = 0.85, show.legend = TRUE) +
    scale_y_discrete(limits = label, expand = expansion(add = 0.5)) +
    fill_scale +
    tile_theme
  if (show_donors) {
    plot <- plot + scale_x_discrete(
      limits = plot_order, labels = donor_labels,
      expand = expansion(add = 0.3)
    ) + theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      axis.title.x = element_text(size = 10),
      plot.margin = margin(0, 6, 4, 6)
    ) + labs(x = "Donor")
  } else {
    plot <- plot + x_scale
  }
  plot
}

# Age and sex colours follow the supplied legend; unavailable values are grey.
age_plot <- make_tile_plot("age", "Age", scale_fill_gradientn(
  colours = c("#F6FBFF", "#CBD9E9", "#93AAC9", "#75629F", "#3C104F"),
  values = rescale(c(20, 30, 40, 55, 70), from = c(20, 70)),
  limits = c(20, 70), oob = squish, na.value = "#BDBDBD",
  breaks = seq(20, 70, 10), name = "Age"
))
sex_plot <- make_tile_plot("sex", "Sex", scale_fill_manual(
  values = c(Female = "#D89A8D", Male = "#91A6C2", Missing = "#BDBDBD"),
  breaks = c("Female", "Male"), name = "Sex"
))
smoking_plot <- make_tile_plot("smoking", "Smoking", scale_fill_manual(
  values = c(No = "#C8DBD2", Yes = "#4B8D79", Missing = "#BDBDBD"),
  breaks = c("No", "Yes"), name = "Smoking"
))
drinking_plot <- make_tile_plot("drinking", "Drinking", scale_fill_manual(
  values = c(No = "#E8D7BA", Yes = "#C48A55", Missing = "#BDBDBD"),
  breaks = c("No", "Yes"), name = "Drinking"
), show_donors = FALSE)

combined_plot <- (burden_plot / age_plot / sex_plot / smoking_plot / drinking_plot) +
  plot_layout(heights = c(6, 0.45, 0.45, 0.45, 0.45), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical")


burden_plot <- burden_plot + scale_fill_manual(values = tissue_palette,
    breaks = tissue_levels, labels = format_tissue_name(tissue_levels), name = 'Tissue') +
    labs(y = '# Deleterious somatic variants') + guides(fill = guide_legend(ncol = 7))
drinking_plot <- drinking_plot + labs(x = '68 donors') +
    theme(axis.title.x = element_text(size = 11))
combined_plot <- (burden_plot / age_plot / sex_plot / smoking_plot / drinking_plot) +
    plot_layout(heights = c(6, .45, .45, .45, .45), guides = 'collect') &
    theme(legend.position = 'bottom', legend.box = 'vertical', text = element_text(family = plot_family))
save_panel(combined_plot, 'c', 18, 11)
