# Source: 2026.06.16_DSA/compare_1.R
# Mutation composition and totals by donor.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(scales)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_1c.RData"))

coord_proportion <- if ("coord_transform" %in% getNamespaceExports("ggplot2")) {
  ggplot2::coord_transform
} else {
  ggplot2::coord_trans
}

proportion_piecewise_trans <- scales::trans_new(
  name = "proportion_piecewise",
  transform = function(x) {
    ifelse(
      x <= 0.25,
      x / 0.25 * (1 / 3),
      1 / 3 + (x - 0.25) / 0.75 * (2 / 3)
    )
  },
  inverse = function(y) {
    ifelse(
      y <= 1 / 3,
      y * 0.25 / (1 / 3),
      0.25 + (y - 1 / 3) * 0.75 / (2 / 3)
    )
  },
  domain = c(0, 1)
)

p_total <- ggplot(type_segments) +
  geom_rect(
    aes(xmin = stack_index - 0.35, xmax = stack_index + 0.35,
        ymin = ymin, ymax = ymax, fill = mutation_type),
    color = NA
  ) +
  scale_fill_manual(values = mutation_type_colors, name = "Mutation type", drop = FALSE) +
  scale_x_continuous(
    breaks = donor_order_dt$stack_index,
    labels = rep("", nrow(donor_order_dt)),
    limits = c(0.5, nrow(donor_order_dt) + 0.5),
    expand = expansion(add = 0)
  ) +
  scale_y_continuous(
    breaks = 0:ceiling(max(type_wide$log2_total)),
    expand = expansion(mult = c(0, 0.15))
  ) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "Total mutations\n(log2 scale)") +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "right",
    plot.margin = margin(10, 10, 2, 10)
  )

p_stack <- ggplot(category_long, aes(x = stack_index, y = proportion, fill = mutation_category)) +
  geom_col(width = 1, color = NA) +
  scale_fill_manual(values = main_category_colors, breaks = category_levels, name = "Category", drop = FALSE) +
  scale_x_continuous(
    breaks = donor_order_dt$stack_index,
    labels = rep("", nrow(donor_order_dt)),
    limits = c(0.5, nrow(donor_order_dt) + 0.5),
    expand = expansion(add = 0)
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    labels = percent_format(accuracy = 1),
    expand = expansion(add = 0)
  ) +
  # Coordinate transformation is applied after stacking, preserving segment totals.
  coord_proportion(
    y = proportion_piecewise_trans,
    ylim = c(0, 1),
    clip = "off"
  ) +
  labs(x = NULL, y = "Proportion\nof mutations") +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    legend.position = "right",
    plot.margin = margin(0, 10, 2, 35)
  )

p_index <- ggplot(
  donor_order_dt,
  aes(
    x = stack_index,
    y = 0.5,
    label = donor_label
  )
) +
  geom_text(color = "black", size = 4, angle = 90, hjust = 0.5, vjust = 0.5) +
  scale_x_continuous(
    breaks = donor_order_dt$stack_index,
    labels = rep("", nrow(donor_order_dt)),
    limits = c(0.5, nrow(donor_order_dt) + 0.5),
    expand = expansion(add = 0)
  ) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(add = 0)) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 12) +
  theme(
    axis.line = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "none",
    plot.margin = margin(0, 10, 6, 10)
  )

p_main <- plot_grid(
  p_total,
  p_stack,
  p_index,
  ncol = 1,
  align = "v",
  axis = "lr",
  rel_heights = c(1.5, 1, 0.42)
)

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- p_main
pdf(file.path(figure_dir, "Figure_1c.pdf"), width = 11.67, height = 9)
print(p_out)
dev.off()
cat("[wrote] out/Figure_1c.pdf\n")
