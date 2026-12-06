library(ggplot2)
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Extended_Figure_5a.RData"))

plot_data <- extended_figure_5a_data
tissues <- names(plot_data$tissue_colors)
bar_width <- .9
bar_panels <- age_panels <- sex_panels <- vector("list", length(tissues))
tissue_widths <- integer(length(tissues))

for (i in seq_along(tissues)) {
  tissue <- tissues[[i]]
  counts <- plot_data$counts[plot_data$counts$Tissue == tissue, ]
  anno <- plot_data$annotations[plot_data$annotations$Tissue == tissue, ]
  tissue_widths[[i]] <- nrow(anno)

  x_scale <- scale_x_continuous(
    breaks = anno$x, labels = rep("", nrow(anno)),
    limits = c(.5, nrow(anno) + .5), expand = c(0, 0)
  )
  bar_panels[[i]] <- ggplot(counts, aes(x, Count_log2, fill = Signature)) +
    geom_col(width = bar_width, position = position_stack(reverse = TRUE)) +
    x_scale +
    scale_y_continuous(expand = expansion(mult = c(0, .04)), labels = scales::comma) +
    scale_fill_manual(values = plot_data$signature_colors,
                      breaks = plot_data$legend_breaks, drop = FALSE, name = "Signature") +
    labs(title = tissue, x = NULL, y = if (i == 1L) "log2(total SBS count)" else NULL) +
    theme_classic() +
    theme(plot.title = element_text(colour = plot_data$tissue_colors[[tissue]],
                                    hjust = .5, face = "bold", size = 10),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(colour = "black"),
          legend.key.size = grid::unit(.4, "cm"), legend.text = element_text(size = 9),
          panel.spacing = grid::unit(0, "lines"), plot.margin = margin(3, 3, 0, 3))

  annotation_theme <- theme_classic() +
    theme(axis.title = element_blank(), axis.text.x = element_blank(),
          axis.ticks = element_blank(), axis.line = element_blank(),
          axis.ticks.y = element_blank(), legend.key.height = grid::unit(.35, "cm"),
          legend.text = element_text(size = 8))
  age_panels[[i]] <- ggplot(anno, aes(x, y = 1, fill = Age)) +
    geom_tile(width = bar_width, height = .9) + x_scale +
    scale_y_continuous(breaks = 1, labels = if (i == 1L) "Age" else "",
                       limits = c(.5, 1.5), expand = c(0, 0)) +
    scale_fill_gradientn(colors = plot_data$age_colors, limits = plot_data$age_limits,
                         na.value = "grey90", name = "Age") +
    annotation_theme + theme(plot.margin = margin(0, 3, 0, 3))
  sex_panels[[i]] <- ggplot(anno, aes(x, y = 1, fill = Sex)) +
    geom_tile(width = bar_width, height = .9) + x_scale +
    scale_y_continuous(breaks = 1, labels = if (i == 1L) "Sex" else "",
                       limits = c(.5, 1.5), expand = c(0, 0)) +
    scale_fill_manual(values = plot_data$sex_colors, na.value = "grey90",
                      drop = FALSE, name = "Sex") +
    annotation_theme + theme(plot.margin = margin(0, 3, 3, 3))
}

extended_figure_5a <- wrap_plots(
  c(bar_panels, age_panels, sex_panels), nrow = 3, widths = tissue_widths,
  heights = c(1, .1, .1), guides = "collect"
) & theme(legend.position = "bottom")

# Display on the current device or let interactive R open its plot window.
# A headless run uses a device that does not write a file.
show_plot <- grDevices::dev.cur() != 1L ||
  (interactive() && (grDevices::dev.interactive(orNone = TRUE) ||
                     identical(getOption("device"), "RStudioGD")))
if (!show_plot) grDevices::pdf(NULL, width = 16, height = 5.5)
tryCatch(print(extended_figure_5a),
         finally = if (!show_plot) invisible(grDevices::dev.off()))

# ---- output (added by figure_data packaging) ----
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
pdf(file.path(figure_dir, "Extended_Figure_5a.pdf"), width = 16, height = 5.5)
print(extended_figure_5a)
dev.off()
cat("[wrote] Extended_Figure_5a.pdf\n")
