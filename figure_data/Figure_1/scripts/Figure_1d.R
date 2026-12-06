# Source: 2026.06.16_DSA/compare_1.R
# Regional composition of mutations in the shared reference region.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_1d.RData"))

pie_group_levels <- c("shared", "DSA-unique")

pie_panels <- list()
for (grp in pie_group_levels) {
  donut_base <- ggplot(pie_summary[pie_group == grp & fraction > 0], aes(x = 2, y = fraction, fill = slice)) +
    geom_col(width = 1, color = "white", linewidth = 0.3) +
    xlim(0.5, 2.5) +
    coord_polar(theta = "y") +
    scale_fill_manual(
      values = pie_slice_colors,
      breaks = pie_slice_levels,
      name = "Region type"
    ) +
    theme_void(base_size = 12) +
    theme(
      legend.position = "none",
      plot.margin = margin(8, 8, 8, 8)
    )
  pie_panels[[grp]] <- ggdraw(donut_base)
}

legend_base <- ggplot(pie_summary[fraction > 0], aes(x = 2, y = fraction, fill = slice)) +
  geom_col(width = 1, color = "white", linewidth = 0.3) +
  xlim(0.5, 2.5) +
  coord_polar(theta = "y") +
  scale_fill_manual(
    values = pie_slice_colors,
    breaks = pie_slice_levels,
    name = "Region type"
  ) +
  theme_void(base_size = 12) +
  theme(
    legend.position = "right",
    legend.key.size = grid::unit(0.35, "cm"),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10)
  )

p_pies <- plot_grid(
  pie_panels[[1]],
  pie_panels[[2]],
  get_legend(legend_base),
  ncol = 3,
  rel_widths = c(1, 1, 0.55)
)

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- p_pies
pdf(file.path(figure_dir, "Figure_1d.pdf"), width = 11, height = 4.2)
print(p_out)
dev.off()
cat("[wrote] out/Figure_1d.pdf\n")
