rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Suppl_Figure_4abcde.RData"))

# ============================================
# Panels a, b, c: Variant summary statistics
# ============================================
summary_panel <- function(data, title, x, breaks = waiver(), labels = waiver(), xlim = NULL) {
  ggplot(data, aes(x = 1, y = {{ x }}, group = 1)) +
    geom_violin(fill = "#B3B3B3", colour = "#B3B3B3", alpha = 0.8,
                linewidth = 0.45, adjust = 4, trim = TRUE, na.rm = TRUE) +
    geom_boxplot(width = 0.12, fill = "white", colour = "#333333",
                 linewidth = 0.35, outlier.shape = NA, na.rm = TRUE) +
    scale_x_continuous(breaks = NULL) +
    scale_y_continuous(breaks = breaks, labels = labels) +
    coord_cartesian(ylim = xlim) +
    labs(title = title, x = NULL, y = title) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.margin = margin(5, 5, 5, 5))
}

alt_max <- ceiling(max(plot_data_summary[metric == "Alt reads"]$value))
p_summary <- (
  summary_panel(plot_data_summary[metric == "MAPQ"], "MAPQ", value) |
  summary_panel(plot_data_summary[metric == "Alt reads"], "Alt reads (log2 count)", value,
                breaks = seq(2, alt_max, by = 1),
                xlim = c(log2(3), alt_max)) |
  summary_panel(plot_data_summary[metric == "VAF"], "VAF", value)
)

# ============================================
# Panel d: Variant caller upset (TO)
# ============================================
make_upset_plot <- function(plot_data, caller_freq) {
  if (!nrow(plot_data)) return(NULL)

  members <- strsplit(plot_data$combination, " + ", fixed = TRUE)
  caller_order <- caller_freq[order(-count)]$caller

  matrix_dt <- CJ(x = plot_data$x, caller = caller_order)
  matrix_dt[, present := mapply(function(x, caller) caller %in% members[[x]], x, caller)]
  matrix_dt[, y := length(caller_order) + 1L - match(caller, caller_order)]

  segments <- matrix_dt[present == TRUE, .(ymin = min(y), ymax = max(y)), by = x]
  row_bands <- data.table(y = seq_along(caller_order))
  row_bands[, fill := ifelse(y %% 2L == 0L, "#f2f2f2", "white")]

  # Bar plot
  bar_plot <- ggplot(plot_data, aes(x = x, y = log2(N + 1))) +
    geom_col(width = 0.26, colour = "white", linewidth = 0.12, fill = "#4d739f") +
    scale_x_continuous(limits = c(0.5, nrow(plot_data) + 0.5), expand = c(0, 0)) +
    labs(y = "Intersection size (log2)", x = NULL) +
    theme_classic(base_size = 10) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(), plot.margin = margin(2, 5.5, 0, 0))

  # Matrix plot
  matrix_plot <- ggplot(matrix_dt, aes(x, y)) +
    geom_rect(data = row_bands, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.47, ymax = y + 0.47, fill = fill),
              inherit.aes = FALSE) +
    geom_point(colour = "#c9c9c9", size = 2.4) +
    geom_segment(data = segments[ymin != ymax],
                 aes(x = x, xend = x, y = ymin, yend = ymax), inherit.aes = FALSE,
                 linewidth = 0.55, colour = "black") +
    geom_point(data = matrix_dt[present == TRUE], colour = "black", size = 2.5) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0.5, nrow(plot_data) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, length(caller_order) + 0.5), expand = c(0, 0)) +
    theme_void() + theme(plot.margin = margin(0, 5.5, 5.5, 23))

  # Set size plot
  set_size <- copy(caller_freq)
  set_size[, y := length(caller_order) + 1L - match(caller, caller_order)]
  set_size[, total_log := log2(count + 1)]

  set_plot <- ggplot(set_size, aes(y = y)) +
    geom_rect(data = row_bands, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.47, ymax = y + 0.47, fill = fill),
              inherit.aes = FALSE) +
    geom_rect(aes(xmin = -total_log, xmax = 0, ymin = y - 0.13, ymax = y + 0.13), fill = "#4d739f") +
    geom_text(aes(x = 0.18, label = caller), hjust = 0, size = 3) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(-max(1, ceiling(max(set_size$total_log))), 11.5),
                       breaks = -seq(0, max(1, ceiling(max(set_size$total_log))), by = 2),
                       labels = seq(0, max(1, ceiling(max(set_size$total_log))), by = 2),
                       expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, length(caller_order) + 0.5), expand = c(0, 0)) +
    labs(x = "Variants per caller (log2)") +
    theme_classic(base_size = 9) +
    theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), plot.margin = margin(0, 0, 5.5, 5.5))

  legend_plot <- ggplot() + theme_void()
  upset_figure <- legend_plot + bar_plot + set_plot + matrix_plot +
    plot_layout(design = "AB\nCD", widths = c(4.0, 8), heights = c(1.8, 1.7))

  return(upset_figure)
}

p_upset_TO <- make_upset_plot(plot_data_upset_TO, caller_freq_TO)

# ============================================
# Panel e: Variant caller upset (non-TO)
# ============================================
p_upset_nonTO <- make_upset_plot(plot_data_upset_nonTO, caller_freq_nonTO)

# Combine all panels
combined_plot <- p_summary / p_upset_TO / p_upset_nonTO +
  plot_layout(heights = c(1, 1.5, 1.5))

pdf(file.path(figure_dir, "Supp_Figure_4abcde.pdf"), width = 12, height = 9)
print(combined_plot)
dev.off()
