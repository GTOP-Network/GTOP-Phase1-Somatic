rm(list = ls())
library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Supp_Figure_9.RData"))

p <- ggplot(
  core_tissue_bins,
  aes(x = tissue_index, y = oe, ymin = ci_low, ymax = ci_high,
      color = expression_bin, group = expression_bin)
) +
  geom_rect(
    data = background_data,
    aes(xmin = tissue_index - 0.5, xmax = tissue_index + 0.5,
        ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE, fill = "#F5F5F5", color = NA
  ) +
  geom_hline(yintercept = 1, linetype = 2,
             color = "grey55", linewidth = 0.35) +
  geom_errorbar(position = position_dodge(width = 0.65),
                width = 0.16, linewidth = 0.35) +
  geom_point(position = position_dodge(width = 0.65),
             size = 2, stroke = 0.2) +
  scale_color_manual(values = expression_palette, drop = FALSE) +
  scale_size_identity(guide = "none") +
  scale_y_continuous(
    name = "Relative O/E gene-body SNV burden (expression bin / tissue-wide)",
    breaks = scales::pretty_breaks(n = 5),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  scale_x_continuous(
    name = NULL,
    breaks = seq_along(core_tissue_order),
    labels = plot_tissue_labels,
    expand = expansion(add = 0.5)
  ) +
  labs(
    color = paste0("Expression quantile (", primary_expression_scheme, ")"),
    caption = paste(
      "Tissues are ordered by high-versus-low expression effect",
      "(effect = 1 - rate ratio); q = BH-FDR within the primary scheme.",
      "Point size increases with mutation sample count;",
      "error bars = 95% CI from mutation-count allocation."
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    legend.title = element_blank(),
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    panel.spacing = grid::unit(0.8, "lines"),
    plot.caption = element_text(hjust = 0)
  )

pdf(file.path(figure_dir, "Supp_Figure_9.pdf"), width = 8, height = 6)
print(p)
dev.off()
