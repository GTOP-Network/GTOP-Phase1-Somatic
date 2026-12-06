library(ggplot2)
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_13.RData"))

signature_colors <- c(
  SBS1 = "#11A579", SBS4 = "#ceba97", SBS5 = "#2F8AC4", SBS6 = "#96CED5",
  SBS8 = "#FEE500", SBS18 = "#7F180D", SBS19 = "#7A5195", SBS22a = "#F97B72",
  SBS22b = "#ffbdce", SBS23 = "#8A9FD1", SBS40a = "#4eb3d3",
  SBS44 = "#A6BDD7", SBS92 = "#C17DA6", SBS96B = "#E68316"
)
mutation_colors <- c(
  "C>A" = "#03BDEE", "C>G" = "#010101", "C>T" = "#E42926",
  "T>A" = "#CBC9C8", "T>C" = "#A0CE63", "T>G" = "#EEC5C0"
)

sample_labels <- suppl_figure_13_data$labels
donut_plots <- spectra_plots <- setNames(vector("list", length(sample_labels)), sample_labels)
signature_breaks <- intersect(names(signature_colors), suppl_figure_13_data$donut$Signature)
substitution_strips <- ggh4x::strip_themed(
  background_x = ggh4x::elem_list_rect(fill = unname(mutation_colors), colour = NA)
)

for (tissue_label in sample_labels) {
  slices <- suppl_figure_13_data$donut[suppl_figure_13_data$donut$Label == tissue_label, ]
  slices <- slices[order(-slices$Pct), ]
  slices$Slice <- seq_len(nrow(slices))
  slices$Midpoint <- cumsum(slices$Pct) - slices$Pct / 2
  slices$Text <- ifelse(
    slices$Pct >= 3, as.character(slices$Signature), ""
  )

  donut_plots[[tissue_label]] <- ggplot(slices, aes(x = 2, y = Pct, fill = Signature)) +
    geom_col(aes(group = Slice), width = 1, colour = "white", linewidth = 0.2,
             position = position_stack(reverse = TRUE), show.legend = TRUE) +
    geom_text(aes(y = Midpoint, label = Text), x = 2.1, size = 3.4, colour = "black") +
    coord_polar(theta = "y") +
    xlim(0.5, 2.8) +
    scale_fill_manual(values = signature_colors, limits = signature_breaks, name = NULL) +
    labs(title = tissue_label) +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"))

  spectrum <- suppl_figure_13_data$spectra[suppl_figure_13_data$spectra$Label == tissue_label, ]
  peaks <- suppl_figure_13_data$peaks[suppl_figure_13_data$peaks$Label == tissue_label, ]
  peak_row <- match(
    paste(peaks$Substitution, peaks$Trinucleotide),
    paste(spectrum$Substitution, spectrum$Trinucleotide)
  )
  peaks$Label_Y <- spectrum$Proportion[peak_row] + 0.05 * max(spectrum$Proportion)
  total <- suppl_figure_13_data$totals$Total[match(tissue_label, suppl_figure_13_data$totals$Label)]

  spectra_plots[[tissue_label]] <- ggplot(
    spectrum, aes(Trinucleotide, Proportion, fill = Substitution)
  ) +
    geom_col(width = 0.6) +
    geom_text(data = peaks, aes(Trinucleotide, Label_Y, label = Peak_Label),
              inherit.aes = FALSE, size = 2.6, fontface = "bold", vjust = 0,
              check_overlap = TRUE) +
    ggh4x::facet_grid2(. ~ Substitution, scales = "free_x", space = "free_x",
                       strip = substitution_strips) +
    scale_fill_manual(values = mutation_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(title = tissue_label, subtitle = sprintf("Total mutations: %d", total),
         x = NULL, y = "Proportion") +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      axis.text.y = element_text(colour = "black"),
      strip.text = element_text(size = 11, face = "bold", colour = "white"),
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      panel.spacing = grid::unit(0.25, "lines"), legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40")
    )
}

suppl_figure_13a <- wrap_plots(donut_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

suppl_figure_13b <- ggplot(suppl_figure_13_data$similarity, aes(X, Y, fill = Cosine)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", Cosine)), size = 3) +
  scale_fill_gradient2(
    limits = c(0, 1), low = "#6D9EC1", mid = "white", high = "#E46726",
    midpoint = 0.5, name = "Cosine\nSim"
  ) +
  coord_fixed() +
  labs(title = "Cross-tissue cosine similarity",
       subtitle = "Mutation spectra (SBS96 proportions)", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    text = element_text(colour = "black"), panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40", margin = margin(b = 8))
  )

suppl_figure_13c <- wrap_plots(spectra_plots, ncol = 1)

suppl_figure_13 <- list(a = suppl_figure_13a, b = suppl_figure_13b, c = suppl_figure_13c)

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- suppl_figure_13
pdf(file.path(figure_dir, "Suppl_Figure_13.pdf"), width = 8, height = 5)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_13.pdf\n")
