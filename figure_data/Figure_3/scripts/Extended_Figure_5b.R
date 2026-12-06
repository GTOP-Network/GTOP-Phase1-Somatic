library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Extended_Figure_5b.RData"))

summary_data <- extended_figure_5b_data$summary
extended_figure_5b <- ggplot(summary_data, aes(Condition, Cosine)) +
  geom_boxplot(width = .38, fill = NA, colour = "black",
               outlier.shape = NA, linewidth = .6) +
  geom_line(aes(group = Tissue, colour = Tissue), linewidth = .5, alpha = .7) +
  geom_point(aes(colour = Tissue), size = 3.5) +
  scale_colour_manual(values = extended_figure_5b_data$tissue_colors,
                      labels = function(x) gsub("_", " ", x)) +
  coord_cartesian(ylim = c(max(0, min(summary_data$Cosine) - .04),
                           min(1, max(summary_data$Cosine) + .04))) +
  labs(x = NULL, y = "Cosine similarity", colour = "Tissue") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right")

show_plot <- grDevices::dev.cur() != 1L ||
  (interactive() && (grDevices::dev.interactive(orNone = TRUE) ||
                     identical(getOption("device"), "RStudioGD")))
if (!show_plot) grDevices::pdf(NULL, width = 6.5, height = 5.5)
tryCatch(print(extended_figure_5b),
         finally = if (!show_plot) invisible(grDevices::dev.off()))

# ---- output (added by figure_data packaging) ----
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
pdf(file.path(figure_dir, "Extended_Figure_5b.pdf"), width = 6.5, height = 5.5)
print(extended_figure_5b)
dev.off()
cat("[wrote] Extended_Figure_5b.pdf\n")
