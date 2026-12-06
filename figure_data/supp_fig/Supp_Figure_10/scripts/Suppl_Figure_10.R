rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(gridExtra)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_10.RData"))

# ============================================
# Panel a: F-value barplot
# ============================================
p_fvalue <- ggplot(plot_data_fvalue, aes(x = reorder(Term_clean, F_value), y = F_value)) +
  geom_bar(stat = "identity", fill = "black", width = 0.8) +
  geom_text(aes(label = Sig_label, y = F_value + 0.2),
            size = 6, hjust = 0, fontface = "bold", color = "black") +
  coord_flip() +
  scale_y_continuous(expand = c(0, 0, 0.05, 0)) +
  labs(x = "", y = "F-value") +
  theme_classic(base_size = 12) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 11),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )

# ============================================
# Panel b: GS3416 SNV/Indel/mtDNA burden (3 panels)
# ============================================
make_panel <- function(data, type, x_label, show_tissues = FALSE) {
  p <- ggplot(data, aes(y = Tissue_Ab, x = .data[[type]], fill = Tissue_Ab)) +
    geom_col(width = 0.72, orientation = "y") +
    scale_fill_manual(values = tissue_colors, guide = "none") +
    scale_y_discrete(drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.10))) +
    labs(title = type, x = x_label, y = NULL) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text = element_text(color = "black"),
      plot.margin = margin(6, 10, 4, 8)
    )
  if (!show_tissues) {
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  return(p)
}

p_snv <- make_panel(plot_data_cc241, "SNV", "SNVs / Mb", show_tissues = TRUE)
p_indel <- make_panel(plot_data_cc241, "Indel", "Indels / Mb")
p_mtdna <- make_panel(plot_data_cc241, "mtDNA", "mtDNA variants")

# Align tissue rows across the three panels
panel_grobs <- local({
  if (grDevices::dev.cur() == 1L) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
  }
  lapply(list(p_snv, p_indel, p_mtdna), ggplotGrob)
})
panel_heights <- do.call(grid::unit.pmax, lapply(panel_grobs, `[[`, "heights"))
panel_grobs <- lapply(panel_grobs, function(g) {
  g$heights <- panel_heights
  g
})

p_cc241 <- arrangeGrob(
  grobs = panel_grobs, nrow = 1, widths = c(1.25, 1, 1)
)

# ============================================
# Panel c: Kendall tau-b correlations (grouped bars)
# ============================================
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

# Combine all panels
combined_plot <- p_fvalue /
  wrap_elements(p_cc241) /
  p_kendall +
  plot_layout(heights = c(1, 0.8, 1))

pdf(file.path(figure_dir, "Supp_Figure_10.pdf"), width = 10, height = 8)
print(combined_plot)
dev.off()
