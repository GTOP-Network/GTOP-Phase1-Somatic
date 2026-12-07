rm(list = ls())
library(ggplot2)
library(grid)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
load(file.path(figure_dir, "input", "Supp_Figure_16.RData"))
pdf(file.path(figure_dir, "Supp_Figure_16.pdf"), width = 12, height = 9)

make_spectrum <- function(x, title, subtitle = NULL) {
  x$Substitution <- factor(substr(x$MutationType, 3, 5),
                            levels = names(mutation_colors))
  x$Trinucleotide <- paste0(substr(x$MutationType, 1, 1),
                             substr(x$MutationType, 3, 3),
                             substr(x$MutationType, 7, 7))
  x <- x[order(x$Substitution, x$MutationType), ]
  p <- ggplot(x, aes(Trinucleotide, Proportion, fill = Substitution)) +
    geom_col(width = 0.5) +
    facet_grid(. ~ Substitution, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = mutation_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = title, subtitle = subtitle, x = NULL, y = "Proportion") +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5,
                                     size = 4.5, colour = "black"),
          axis.text.y = element_text(size = 6, colour = "black"),
          axis.title.y = element_text(size = 7),
          strip.text = element_text(size = 8, face = "bold", colour = "white"),
          strip.background = element_rect(fill = "grey50", colour = NA),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.spacing = unit(.35, "lines"), legend.position = "none",
          plot.title = element_text(hjust = .5, face = "bold", size = 9),
          plot.subtitle = element_text(hjust = .5, size = 7.5, colour = "#444444"))
  g <- ggplot_gtable(ggplot_build(p))
  strips <- which(grepl("^strip-t", g$layout$name))
  for (i in seq_along(strips)) {
    rect <- which(grepl("rect", g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
    g$grobs[[strips[i]]]$grobs[[1]]$children[[rect]]$gp$fill <-
      mutation_colors[[levels(x$Substitution)[i]]]
    g$grobs[[strips[i]]]$grobs[[1]]$children[[rect]]$gp$col <- NA
  }
  g
}

for (item in plot_data) {
  n_cos <- length(item$cosmic)
  n_rows <- max(2L, n_cos)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(n_rows, 3,
    widths = unit(c(5, .4, 5), "null"), heights = unit(rep(1, n_rows), "null"))))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid.draw(make_spectrum(item$denovo, item$sig)); popViewport()
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid.draw(make_spectrum(item$reconst, paste0(item$sig, " (Reconstructed)"),
                          sprintf("Cosine Similarity = %.2f", item$cosine)))
  popViewport()
  for (i in seq_along(item$cosmic)) {
    pushViewport(viewport(layout.pos.row = i, layout.pos.col = 3))
    grid.draw(make_spectrum(item$cosmic[[i]],
      sprintf("%s  (%.1f%%)", names(item$cosmic)[i], item$weights[i] * 100)))
    popViewport()
  }
  popViewport()
}
dev.off()
