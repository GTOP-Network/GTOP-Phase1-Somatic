library(ggplot2)
library(grid)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
load(file.path(figure_dir, "input", "Extended_Figure_4.RData"))

plot_spectrum <- function(x, title) {
  x$Substitution <- factor(substr(x$MutationType, 3, 5),
                            levels = names(mutation_colors))
  x$FivePrime <- substr(x$MutationType, 1, 1)
  x$ThreePrime <- substr(x$MutationType, 7, 7)
  x$Trinucleotide <- paste0(x$FivePrime, substr(x$MutationType, 3, 3), x$ThreePrime)
  x <- x[order(x$Substitution, x$FivePrime, x$ThreePrime), ]
  p <- ggplot(x, aes(Trinucleotide, Proportion, fill = Substitution)) +
    geom_col(width = .5) +
    facet_grid(. ~ Substitution, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = mutation_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, .05))) +
    labs(title = title, x = NULL, y = "Proportion") +
    theme_minimal(base_size = 9) +
    theme(axis.text = element_text(size = 7, colour = "black"),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 6),
      axis.title.y = element_text(size = 9),
      strip.text = element_text(size = 10, face = "bold", colour = "white"),
      strip.background = element_rect(fill = "grey50", colour = NA),
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      panel.spacing = unit(.3, "lines"), legend.position = "none",
      plot.title = element_text(hjust = .5, face = "bold", size = 12))
  g <- ggplot_gtable(ggplot_build(p))
  strips <- which(grepl("strip-t", g$layout$name))
  for (i in seq_along(strips)) {
    j <- which(grepl("rect", g$grobs[[strips[i]]]$grobs[[1]]$childrenOrder))
    g$grobs[[strips[i]]]$grobs[[1]]$children[[j]]$gp$fill <- mutation_colors[i]
    g$grobs[[strips[i]]]$grobs[[1]]$children[[j]]$gp$col <- NA
  }
  g
}

n <- length(representatives)
cols <- min(2L, n)

dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
pdf(file.path(figure_dir, "Extended_Figure_4.pdf"), width = 10, height = 6)
grid.newpage()
pushViewport(viewport(layout = grid.layout(ceiling(n / cols), cols)))
for (i in seq_len(n)) {
  pushViewport(viewport(layout.pos.row = ceiling(i / cols),
                        layout.pos.col = ((i - 1) %% cols) + 1))
  grid.draw(plot_spectrum(representatives[[i]]$data,
                          representatives[[i]]$title))
  popViewport()
}
popViewport()
dev.off()
cat("[wrote] out/Extended_Figure_4.pdf\n")
