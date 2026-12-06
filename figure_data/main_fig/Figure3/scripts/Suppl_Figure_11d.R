library(ggplot2)
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_11d.RData"))

mutation_colors <- c(
  "C>A" = "#03BDEE", "C>G" = "#010101", "C>T" = "#E42926",
  "T>A" = "#CBC9C8", "T>C" = "#A0CE63", "T>G" = "#EEC5C0"
)
substitution_strips <- ggh4x::strip_themed(
  background_x = ggh4x::elem_list_rect(fill = unname(mutation_colors), colour = NA)
)

sample_labels <- suppl_figure_11d_data$annotations$Sample
spectrum_plots <- setNames(vector("list", length(sample_labels)), sample_labels)
for (i in seq_along(sample_labels)) {
  sample_label <- sample_labels[i]
  annotation <- suppl_figure_11d_data$annotations[i, ]
  spectrum <- subset(suppl_figure_11d_data$spectra, Sample == sample_label)
  peaks <- subset(suppl_figure_11d_data$peaks, Sample == sample_label)

  spectrum_plots[[sample_label]] <- ggplot(
    spectrum, aes(Trinucleotide, Mean_Proportion, fill = Substitution)
  ) +
    geom_col(width = 0.6) +
    geom_text(
      data = peaks,
      aes(Trinucleotide, Label_Y, label = Peak_Label, hjust = Hjust),
      inherit.aes = FALSE, size = 2.6, fontface = "bold", vjust = 0,
      check_overlap = TRUE
    ) +
    ggh4x::facet_grid2(. ~ Substitution, scales = "free_x", space = "free_x",
                       strip = substitution_strips) +
    scale_fill_manual(values = mutation_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(title = sample_label,
         subtitle = sprintf("SBSN proportion: %.3f | %d mutations",
                            annotation$SBSN_Proportion, annotation$Total_Mutations),
         x = "", y = "Proportion") +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      axis.text.y = element_text(colour = "black"),
      strip.text = element_text(size = 11, face = "bold", colour = "white"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing = grid::unit(0.25, "lines"),
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40")
    )
}

suppl_figure_11d <- wrap_plots(spectrum_plots, ncol = 1)

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- suppl_figure_11d
pdf(file.path(figure_dir, "Suppl_Figure_11d.pdf"), width = 7, height = 5)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_11d.pdf\n")
