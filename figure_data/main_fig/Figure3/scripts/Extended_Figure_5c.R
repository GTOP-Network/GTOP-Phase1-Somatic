library(ggplot2)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Extended_Figure_5c.RData"))

plot_data <- extended_figure_5c_data
tissue_levels <- levels(plot_data$clock$Tissue)
gray_tissues <- data.frame(x = seq_along(tissue_levels)[seq_along(tissue_levels) %% 2L == 0L])

extended_figure_5c <- ggplot(
  plot_data$clock,
  aes(x = as.integer(Tissue), y = Pct, fill = Signature,
      group = interaction(Tissue, Signature))
) +
  geom_rect(data = gray_tissues,
            aes(xmin = x - .5, xmax = x + .5, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey95", colour = NA) +
  scale_x_continuous(breaks = seq_along(tissue_levels), labels = tissue_levels,
                     expand = expansion(add = .5)) +
  geom_boxplot(position = position_dodge(width = .8), width = .7,
               outlier.size = .6, na.rm = TRUE) +
  scale_fill_manual(values = plot_data$signature_colors, drop = FALSE) +
  labs(x = "Tissue", y = "Clock signature contribution (%)", fill = "Signature") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

show_plot <- grDevices::dev.cur() != 1L ||
  (interactive() && (grDevices::dev.interactive(orNone = TRUE) ||
                     identical(getOption("device"), "RStudioGD")))
if (!show_plot) grDevices::pdf(NULL, width = 10, height = 3.5)
tryCatch(print(extended_figure_5c),
         finally = if (!show_plot) invisible(grDevices::dev.off()))

# ---- output (added by figure_data packaging) ----
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
pdf(file.path(figure_dir, "Extended_Figure_5c.pdf"), width = 10, height = 3.5)
print(extended_figure_5c)
dev.off()
cat("[wrote] Extended_Figure_5c.pdf\n")
