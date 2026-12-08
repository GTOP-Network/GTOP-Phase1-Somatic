# Reproduce the performance-filtered signature-ablation panel from packaged tables.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
package <- dirname(dirname(script))
base <- file.path(package, "input", "Fig4f_g")
output <- file.path(package, "reproduced")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
p_cutoff <- .05
output_name <- "Fig4f_g.pdf"
width_pt <- 575
height_pt <- 285
combined <- fread(file.path(base, "performance_filtered_age_gap.csv"))
joint <- fread(file.path(base, "joint_summary_all.csv"))

variant_counts <- fread(file.path(base, "signature_variant_counts.csv"))
perf <- merge(combined[n_samples >= 3], variant_counts, by = "signature")
perf[, `:=`(impact_signed = overall_dMAE - overall_random_median,
            impact_p = overall_p)]
signature_label <- function(signature) {
  fifelse(signature == "SBS96B", "SBSN", sub("_b$", "/b", signature))
}
perf[, label := signature_label(signature)]
eligible <- merge(
  combined[n_samples >= 3 & overall_p > p_cutoff, .(signature, n_samples)],
  variant_counts, by = "signature"
)
eligible[, label := signature_label(signature)]
age <- merge(
  eligible,
  joint[, .(signature, extra_change, p_two_sided)],
  by = "signature", all.x = TRUE
)
stopifnot(!anyDuplicated(perf$signature), !anyDuplicated(age$signature),
          all(is.finite(perf$impact_signed)), all(is.finite(age$extra_change)),
          all(is.finite(perf$n_samples) & perf$n_samples > 0),
          all(is.finite(perf$n_variants) & perf$n_variants > 0),
          all(is.finite(perf$impact_p) & perf$impact_p > 0 & perf$impact_p <= 1),
          all(is.finite(age$p_two_sided) & age$p_two_sided > 0 & age$p_two_sided <= 1))
perf[, neglogp := -log10(impact_p)]
age[, neglogp := -log10(p_two_sided)]
sbs_colors <- c(
  SBS1 = "#13A578", SBS5 = "#2F8AC4", SBS40a = "#4FB3D3",
  SBS4 = "#CEBA98", SBS92 = "#C07EA4", SBS18 = "#81170D",
  SBS22a = "#F97B73", SBS22b = "#FFBDCF",
  SBS8 = "#FFE501", SBS19 = "#7A5196", SBS23 = "#8BA0D2", SBSN = "#E58315"
)
sbs_colors <- c(sbs_colors, SBS22a_b = sbs_colors[["SBS22a"]], SBS96B = sbs_colors[["SBSN"]])
stopifnot(all(perf$signature %in% names(sbs_colors)))
signature_colour <- scale_colour_manual(values = sbs_colors, guide = "none")
y_ticks <- seq(0, ceiling(max(perf$neglogp, age$neglogp)))
sample_size <- scale_size(
  name = "Samples (n)", limits = c(0, max(c(perf$n_samples, age$n_samples))),
  breaks = c(4, 100, 320), range = c(2.5, 6.5),
  guide = guide_legend(order = 1, override.aes = list(shape = 19, colour = "grey35", alpha = 1))
)

variant_limits <- range(c(perf$n_variants, age$n_variants))
variant_shade <- scale_alpha_continuous(
  trans = "log10", range = c(.25, 1), limits = variant_limits, guide = "none"
)
variant_guide <- scale_fill_gradient(
  name = "Variants removed", trans = "log10", limits = variant_limits,
  low = "#C7C7C7", high = "#202020", breaks = c(500, 5000, 50000),
  labels = scales::label_number(scale_cut = scales::cut_short_scale()),
  space = "Lab",
  guide = guide_colourbar(order = 2, barwidth = grid::unit(26, "mm"),
                          barheight = grid::unit(2.5, "mm"))
)

volcano <- function(data, mapping, x, step, label_size = 3) {
  data <- data[order(-n_samples)]
  x_breaks <- seq(floor(min(x, 0) / step) * step,
                  ceiling(max(x, 0) / step) * step, by = step)
  ggplot(data, mapping) +
    geom_hline(yintercept = -log10(p_cutoff), colour = "grey55",
               linetype = "dashed", linewidth = .4) +
    geom_vline(xintercept = 0, colour = "grey72", linetype = "dashed", linewidth = .4) +
    geom_point(aes(size = n_samples, alpha = n_variants, colour = signature),
               shape = 19) +
    # Supply a continuous grayscale key for point opacity on the white background.
    geom_point(aes(fill = n_variants), shape = 21, size = 0, stroke = 0,
               colour = "transparent", alpha = 0, show.legend = TRUE) +
    geom_text_repel(
      aes(label = label, point.size = n_samples), colour = "grey15",
      size = label_size, lineheight = .9, box.padding = .55, point.padding = .45, force = 3, force_pull = .35,
      min.segment.length = 0, segment.colour = "grey58", segment.size = .25,
      max.overlaps = Inf, seed = 3
    ) +
    scale_size(aesthetics = "point.size", guide = "none",
                    limits = c(0, max(c(perf$n_samples, age$n_samples))), range = c(2.5, 6.5)) +
    sample_size + signature_colour + variant_shade + variant_guide +
    expand_limits(x = range(x_breaks), y = range(y_ticks)) +
    scale_x_continuous(breaks = x_breaks, expand = expansion(mult = .06)) +
    scale_y_continuous(breaks = y_ticks, expand = expansion(mult = c(.06, .07))) +
    labs(y = expression(-log[10](italic(P)))) +
    theme_classic(base_size = 10) +
    theme(
      axis.line = element_line(colour = "black", linewidth = .4),
      axis.ticks = element_line(colour = "black", linewidth = .35),
      axis.ticks.length = grid::unit(1.2, "mm"),
      axis.text = element_text(colour = "black", size = 12),
      axis.title = element_text(colour = "black", size = 12),
      axis.title.x = element_text(margin = margin(t = 5, b = 16)),
      axis.title.y = element_text(margin = margin(r = 5)),
      legend.key.width = grid::unit(3.7, "mm"),
      legend.key.height = grid::unit(7, "mm"),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 10),
      plot.margin = margin(5, 9, 4, 6)
    )
}

perf_plot <- volcano(
  perf, aes(impact_signed, neglogp), perf$impact_signed, 2,
  label_size = 3
) +
  labs(x = "Pooled MAE increase (years)")
age_plot <- volcano(
  age, aes(extra_change, neglogp), age$extra_change, 1
) +
  labs(x = "Pooled age-gap increase (years)")

category_signatures <- list(
  "Clock-like" = c("SBS1", "SBS5", "SBS40a"),
  "Tobacco" = c("SBS4", "SBS92"),
  "ROS" = "SBS18",
  "AA exposure" = "SBS22a_b",
  "Unknown" = c("SBS8", "SBS19", "SBS23", "SBS96B")
)
category_signatures <- lapply(category_signatures, intersect, y = perf$signature)
category_key <- gtable::gtable(heights = grid::unit(13, "pt"))
for (category in names(category_signatures)) {
  signatures <- category_signatures[[category]]
  if (!length(signatures)) next
  swatch_width <- grid::unit(length(signatures) * 6 + 4, "pt")
  label <- grid::textGrob(category, x = swatch_width, hjust = 0,
                          gp = grid::gpar(fontsize = 10))
  swatches <- grid::pointsGrob(
    x = grid::unit(seq_along(signatures) * 6 - 3, "pt"),
    y = grid::unit(rep(.5, length(signatures)), "npc"), pch = 19,
    size = grid::unit(4.5, "pt"), gp = grid::gpar(col = unname(sbs_colors[signatures]))
  )
  category_key <- gtable::gtable_add_cols(
    category_key, swatch_width + grid::grobWidth(label) + grid::unit(10, "pt")
  )
  category_key <- gtable::gtable_add_grob(
    category_key, grid::grobTree(swatches, label), 1L, ncol(category_key)
  )
}

figure <- (perf_plot + age_plot + plot_layout(widths = c(1, 1), guides = "collect")) &
  theme(legend.position = "bottom", legend.box.spacing = grid::unit(3, "pt"),
        legend.margin = margin(b = 0), plot.margin = margin(5, 9, 0, 6))

grDevices::pdf(file = NULL, width = width_pt / 72, height = height_pt / 72)
layout <- patchwork::patchworkGrob(figure)
dev.off()
layout <- gtable::gtable_add_rows(layout, grid::unit(13, "pt"))
layout <- gtable::gtable_add_grob(
  layout, grid::grobTree(category_key, vp = grid::viewport(width = sum(category_key$widths))),
  nrow(layout), 1L, r = ncol(layout), name = "signature-category-legend"
)
grDevices::pdf(file.path(output, output_name), width = width_pt / 72, height = height_pt / 72)
grid::grid.newpage()
grid::grid.draw(layout)
dev.off()
