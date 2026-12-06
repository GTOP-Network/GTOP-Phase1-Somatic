suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_6.RData"))

# F values and variance explained
p_fvalue <- local({
  dat <- plot_data_fvalue
  row_scale <- scale_y_continuous(
    limits = c(0.4, nrow(dat) + 0.6),
    breaks = dat$Row,
    labels = dat$Term_clean,
    expand = expansion(0)
  )
  panel_theme <- theme_minimal(base_size = 11) +
    theme(
      text = element_text(color = "black"),
      axis.title.y = element_blank(),
      axis.text = element_text(color = "black"),
      axis.ticks.x = element_line(color = "black", linewidth = 0.3),
      axis.line.x = element_line(color = "black", linewidth = 0.3),
      panel.grid = element_blank(),
      plot.margin = margin(3, 9, 2, 9)
    )

  f_max <- max(dat$F_value)
  f_value_plot <- ggplot(dat, aes(y = Row)) +
    geom_col(aes(x = F_value), orientation = "y", width = 0.62, fill = "black") +
    geom_text(
      data = dat[dat$Significant, ], aes(x = F_value + 0.03 * f_max),
      label = "*", color = "black", hjust = 1, vjust = 0.75, size = 4
    ) +
    scale_x_reverse(
      limits = c(1.15 * f_max, 0), breaks = pretty(c(0, f_max), n = 4),
      expand = expansion(0)
    ) +
    row_scale + panel_theme + labs(x = "F-value")

  pct_max <- max(dat$Bar_pct, na.rm = TRUE)
  variance_plot <- ggplot(dat, aes(y = Row)) +
    geom_col(
      data = dat[!is.na(dat$Bar_pct), ], aes(x = Bar_pct),
      orientation = "y", width = 0.62, fill = "black"
    ) +
    geom_text(
      data = dat[is.na(dat$Bar_pct), ],
      label = "Not estimable", x = 0.03 * pct_max, hjust = 0, size = 3.1, color = "black"
    ) +
    scale_x_continuous(
      limits = c(0, 1.12 * pct_max), breaks = pretty(c(0, pct_max), n = 3),
      labels = scales::label_number(suffix = "%"), expand = expansion(0)
    ) +
    row_scale + panel_theme + theme(axis.text.y = element_blank()) +
    labs(x = "Variance explained (%)")

  wrap_plots(f_value_plot, variance_plot, nrow = 1) +
    plot_annotation(theme = theme(plot.margin = margin(8, 10, 10, 8)))
})

# Kendall tau-b correlations
comparison_colors <- c("SNV-Indel" = "#7f95c2",
                      "SNV-mtDNA" = "#51ad92",
                      "Indel-mtDNA" = "#ed8661")

# Create alternating background shading
n_donors <- length(unique(plot_data_kendall$donor_display))
shading_data <- data.frame(
  xmin = seq(0.5, n_donors - 0.5, by = 2),
  xmax = seq(1.5, n_donors + 0.5, by = 2),
  ymin = -1,
  ymax = 1
)

p_kendall <- ggplot(plot_data_kendall, aes(x = donor_display, y = kendall_tau, fill = comparison)) +
  geom_rect(data = shading_data,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "gray85", alpha = 0.5, inherit.aes = FALSE) +
  geom_col(position = position_dodge(width = 0.9), width = 0.9) +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.3) +
  scale_fill_manual(values = comparison_colors, name = "Comparison") +
  scale_y_continuous(breaks = seq(-1, 1, by = 0.2), limits = c(-1, 1)) +
  labs(x = "Donor", y = "Kendall's tau") +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.position = "top",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )

combined_plot <- wrap_elements(full = p_fvalue) / p_kendall

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- combined_plot
pdf(file.path(figure_dir, "Suppl_Figure_6.pdf"), width = 10, height = 8)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_6.pdf\n")
