rm(list = ls())
library(data.table)
library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

if (!requireNamespace("ggpointdensity", quietly = TRUE)) {
  # 可选的本地 R 库路径，由环境变量提供
if (nzchar(Sys.getenv("GGPOINTDENSITY_LIB"))) .libPaths(c(.libPaths(), Sys.getenv("GGPOINTDENSITY_LIB")))
}

# Mappability scores and summaries of differences in read ratios.
load(file.path(figure_dir, "input", "Supp_Figure_7ab.RData"))

analysis_region_levels <- c(
  "easy region",
  "tandem repeat / homopolymer",
  "extreme GC",
  "segmental duplication",
  "low mappability"
)

mappability_panels <- lapply(analysis_region_levels, function(region_name) {
  panel_dt <- mappability_dt[region_slice == region_name]
  ggplot(panel_dt, aes(x = dsa_mappability, y = hg38_mappability)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.4, color = "grey40") +
    ggpointdensity::geom_pointdensity(size = 0.45, alpha = 0.9, adjust = 0.4, na.rm = TRUE) +
    viridis::scale_color_viridis(option = "magma", name = "Point density") +
    scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.5),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.5),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    coord_equal() +
    labs(
      x = "DSA read mappability",
      y = "hg38 read mappability",
      title = region_name
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.text = element_text(color = "black"),
      legend.position = "right",
      legend.key.height = grid::unit(0.28, "cm"),
      legend.key.width = grid::unit(0.28, "cm"),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 9),
      plot.margin = margin(8, 6, 8, 6)
    )
})

p_mappability <- cowplot::plot_grid(
  plotlist = mappability_panels,
  nrow = 1,
  align = "h"
)

delta_metric_specs <- list(
  list(
    metric = "soft clipped reads",
    dsa_col = "dsa_softclip_fraction",
    hg38_col = "hg38_softclip_fraction",
    random_suffix = "softclip_fraction"
  ),
  list(
    metric = "supplementary reads",
    dsa_col = "dsa_supplementary_fraction",
    hg38_col = "hg38_supplementary_fraction",
    random_suffix = "supplementary_fraction"
  ),
  list(
    metric = "discordant reads",
    dsa_col = "dsa_discordant_fraction",
    hg38_col = "hg38_discordant_fraction",
    random_suffix = "discordant_fraction"
  ),
  list(
    metric = "low MAPQ reads",
    dsa_col = "dsa_low_mapq_fraction",
    hg38_col = "hg38_low_mapq_fraction",
    random_suffix = "low_mapq_fraction"
  ),
  list(
    metric = "mismatch reads",
    dsa_col = "dsa_mismatch_rate",
    hg38_col = "hg38_mismatch_rate",
    random_suffix = "mismatch_fraction"
  )
)

delta_metric_levels <- vapply(delta_metric_specs, `[[`, character(1), "metric")
delta_class_levels <- c("delta < 0", "delta = 0", "delta > 0")
delta_class_colors <- c(
  "delta < 0" = "#beb8dc",
  "delta = 0" = "#D0D0D0",
  "delta > 0" = "#8ecfc9"
)
delta_source_levels <- c("DSA-unique liftable", "random control")


  
p_delta <- ggplot(delta_counts, aes(x = source, y = fraction, fill = delta_class)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  facet_wrap(~metric, nrow = 1) +
  scale_fill_manual(
    values = delta_class_colors,
    breaks = delta_class_levels,
    drop = FALSE,
    name = "Delta class"
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.25),
    expand = expansion(mult = c(0, 0.2))
  ) +
  coord_cartesian(ylim = c(0, 1.22), clip = "off") +
  labs(
    x = NULL,
    y = "Proportion of sites",
    title = "DSA minus hg38 read-ratio delta classes"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 35, hjust = 1),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5),
    plot.margin = margin(10, 10, 8, 10)
  )

pdf(file.path(figure_dir, "Supp_Figure_7a.pdf"), width = 16, height = 3.4)
print(p_mappability)
dev.off()

pdf(file.path(figure_dir, "Supp_Figure_7b.pdf"), width = 10, height = 8)
print(p_delta)
dev.off()
