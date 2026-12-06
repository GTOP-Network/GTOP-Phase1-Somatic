library(ggplot2)
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_11e.RData"))

mutation_colors <- c(
  "C>A" = "#03BDEE", "C>G" = "#010101", "C>T" = "#E42926",
  "T>A" = "#CBC9C8", "T>C" = "#A0CE63", "T>G" = "#EEC5C0"
)
substitution_strips <- ggh4x::strip_themed(
  background_x = ggh4x::elem_list_rect(fill = unname(mutation_colors), colour = NA)
)
blank_axis_text <- element_blank()

annotations <- suppl_figure_11e_data$annotations
shared_ylim <- c(0, 1.18 * max(subset(
  suppl_figure_11e_data$spectra, Panel != "residual"
)$Mean_Proportion))
spectrum_plots <- setNames(vector("list", nrow(annotations)), annotations$Panel)

for (i in seq_len(nrow(annotations))) {
  panel <- annotations$Panel[i]
  annotation <- annotations[i, ]
  spectrum <- subset(suppl_figure_11e_data$spectra, Panel == panel)
  peaks <- subset(suppl_figure_11e_data$peaks, Panel == panel)
  show_strip <- panel == "original"
  show_context <- panel == "residual"

  spectrum_plot <- ggplot(spectrum, aes(Trinucleotide, Mean_Proportion, fill = Substitution)) +
    geom_col(width = 0.6) +
    geom_text(
      data = peaks,
      aes(Trinucleotide, Label_Y, label = Peak_Label, hjust = Hjust),
      inherit.aes = FALSE, size = 2.6, fontface = "bold", vjust = 0,
      check_overlap = TRUE
    ) +
    scale_fill_manual(values = mutation_colors) +
    scale_y_continuous(
      limits = if (show_context) NULL else shared_ylim,
      expand = expansion(mult = c(0, 0.18))
    ) +
    labs(title = annotation$Title, subtitle = annotation$Subtitle, x = "", y = "Proportion") +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = if (show_context) {
        element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6)
      } else blank_axis_text,
      axis.text.y = element_text(colour = "black"),
      strip.text = if (show_strip) {
        element_text(size = 11, face = "bold", colour = "white")
      } else blank_axis_text,
      strip.background = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing = grid::unit(0.25, "lines"),
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40")
    )

  if (show_strip) {
    spectrum_plot <- spectrum_plot +
      ggh4x::facet_grid2(. ~ Substitution, scales = "free_x", space = "free_x",
                         strip = substitution_strips)
  } else {
    spectrum_plot <- spectrum_plot +
      facet_grid(. ~ Substitution, scales = "free_x", space = "free_x")
  }
  spectrum_plots[[panel]] <- spectrum_plot
}

suppl_figure_11e <- wrap_plots(spectrum_plots, ncol = 1, heights = rep(1, nrow(annotations)))

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- suppl_figure_11e
pdf(file.path(figure_dir, "Suppl_Figure_11e.pdf"), width = 7, height = 5)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_11e.pdf\n")
