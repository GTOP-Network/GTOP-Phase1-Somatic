rm(list = ls())
library(data.table)
library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

# Mappability scores for the five genomic regions.
load(file.path(figure_dir, "input", "Supp_Figure_4a.RData"))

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

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- p_mappability
pdf(file.path(figure_dir, "Supp_Figure_4a.pdf"), width = 16, height = 3.4)
print(p_out)
dev.off()
cat("[wrote] out/Supp_Figure_4a.pdf\n")
