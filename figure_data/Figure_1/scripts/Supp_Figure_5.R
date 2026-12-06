library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Supp_Figure_5.RData"))

dodge <- position_dodge(width = 0.65)

p <- ggplot(core_tissue_bins, 
  aes(tissue_index, oe, ymin = ci_low, ymax = ci_high,
      color = expression_bin, group = expression_bin)
) +
  geom_rect(
    data = background_data,
    aes(xmin = tissue_index - 0.5, xmax = tissue_index + 0.5,
        ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE, fill = "#F5F5F5", color = NA
  ) +
  geom_hline(yintercept = 1, linetype = 2, color = "grey55", linewidth = 0.35) +
  geom_errorbar(position = dodge,
                width = 0.16, linewidth = 0.35) +
  geom_point(position = dodge, size = 2, stroke = 0.2) +
  scale_color_manual(values = expression_palette, drop = FALSE) +
  scale_y_continuous(
    breaks = scales::pretty_breaks(n = 5),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  scale_x_continuous(
    breaks = seq_along(core_tissue_order),
    labels = plot_tissue_labels,
    expand = expansion(add = 0.5)
  ) +
  labs(x = NULL, y = "Relative gene-body SNV O/E", color = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "top"
  )

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- p
pdf(file.path(figure_dir, "Supp_Figure_5.pdf"), width = 12, height = 6)
print(p_out)
dev.off()
cat("[wrote] out/Supp_Figure_5.pdf\n")
