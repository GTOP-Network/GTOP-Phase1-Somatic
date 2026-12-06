rm(list = ls())

library(data.table)
library(ggplot2)
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_3f.RData"))

sbs6_cols <- c(
  "C>A" = "#1EBFF0", "C>G" = "#050708", "C>T" = "#E62725",
  "T>A" = "#CBCACB", "T>C" = "#A1CE63", "T>G" = "#EDB6C2"
)
sbs6_levels <- names(sbs6_cols)
bases <- c("A", "C", "G", "T")
sbs96_levels <- unlist(lapply(sbs6_levels, function(substitution)
  as.vector(outer(bases, bases, function(left, right)
    paste0(left, "[", substitution, "]", right)))))

stopifnot(
  nrow(spectra) == 2L * length(sbs96_levels),
  setequal(spectra$sbs96, sbs96_levels),
  setequal(spectra$source, c("Our data", "Public reference")),
  nrow(similarity) == 1L
)

spectra[, channel := match(sbs96, sbs96_levels)]
spectra[, substitution := factor(substitution, levels = sbs6_levels)]
strips <- data.table(
  substitution = factor(sbs6_levels, levels = sbs6_levels),
  xmin = seq(0.5, 80.5, by = 16),
  xmax = seq(16.5, 96.5, by = 16),
  x = seq(8.5, 88.5, by = 16)
)
y_top <- max(spectra$proportion) * 1.05
strips[, `:=`(ymin = y_top, ymax = y_top * 1.10, y = y_top * 1.05)]

make_spectrum_plot <- function(source_name, subtitle = NULL) {
  panel <- spectra[source == source_name]
  ggplot(panel, aes(x = channel, y = proportion, fill = substitution)) +
    geom_col(width = 0.5) +
    geom_rect(
      data = strips,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
          fill = substitution),
      inherit.aes = FALSE
    ) +
    geom_text(
      data = strips,
      aes(x = x, y = y, label = substitution),
      inherit.aes = FALSE, colour = "white", fontface = "bold", size = 2.7
    ) +
    scale_fill_manual(values = sbs6_cols, guide = "none") +
    scale_x_continuous(
      breaks = seq_along(sbs96_levels),
      labels = paste0(substr(sbs96_levels, 1L, 1L),
                      substr(sbs96_levels, 3L, 3L),
                      substr(sbs96_levels, 7L, 7L)),
      limits = c(0.5, 96.5), expand = c(0, 0)
    ) +
    scale_y_continuous(limits = c(0, y_top * 1.11), expand = c(0, 0)) +
    labs(title = source_name, subtitle = subtitle, x = NULL, y = "Proportion") +
    theme_minimal(base_size = 8) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                 size = 4.5, colour = "black"),
      axis.text.y = element_text(size = 6, colour = "black"),
      axis.title.y = element_text(size = 7),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 9,
                                margin = margin(b = 2)),
      plot.subtitle = element_text(hjust = 0.5, size = 7.5,
                                   colour = "#444444", margin = margin(b = 2))
    )
}

spectrum_plot <- make_spectrum_plot("Our data") /
  make_spectrum_plot(
    "Public reference",
    sprintf("Cosine Similarity = %.2f", similarity$cosine_similarity)
  )

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- spectrum_plot
pdf(file.path(figure_dir, "Suppl_Figure_3f.pdf"), width = 10, height = 5)
print(p_out)
dev.off()
cat("[wrote] out/Suppl_Figure_3f.pdf\n")
