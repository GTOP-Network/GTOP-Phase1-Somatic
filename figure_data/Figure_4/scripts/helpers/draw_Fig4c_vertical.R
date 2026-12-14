vertical_scales <- list(
    scale_fill_gradient2(low = negative_colour, mid = "#D1D1D1", high = positive_colour,
                         midpoint = 0, limits = c(-coef_limit, coef_limit),
                         name = "Mean EN coefficient",
                         guide = guide_colourbar(direction = "vertical", order = 1L,
                           theme = theme(legend.title.position = "top",
                             legend.key.width = grid::unit(3, "mm"),
                             legend.key.height = grid::unit(23, "mm")))),
    scale_radius(name = "Mean feature z-score", limits = c(-2, 2),
                          range = c(0.8, 5.2), breaks = c(-2, 0, 2),
                          transform = scales::transform_pseudo_log(sigma = 0.15),
                          guide = guide_legend(order = 2, ncol = 1,
                            theme = theme(legend.title.position = "top"),
                            override.aes = list(fill = "grey70")))
  )

# Transpose the dot matrix. Keep tissues and age groups in their original order.
dots[, feature_column := match(as.character(row_label), row_labels)]
stopifnot(!anyNA(dots$feature_column))
n_positive <- n_rows - n_negative
n_age_rows <- length(order_t) * length(age_labels)
age_keys <- data.table(tissue_row = seq_len(n_age_rows),
                       age_group = rep(age_labels, times = length(order_t)))
age_colours <- setNames(c("#50A2A7", "#C28F21", "#9B2915"), age_labels)
tissue_breaks <- seq_along(order_t) * length(age_labels) - 1
tissue_names <- tissue_abbreviate(gsub("_", " ", order_t))
tissue_boundaries <- seq(3.5, n_age_rows - .5, by = 3)
x_limits <- c(.02, n_rows + .5)

vertical <- ggplot(dots, aes(feature_column, column_index)) +
  geom_point(aes(fill = mean_coefficient, size = pmax(-2, pmin(2, mean_z))),
             shape = 21, colour = "#858585", stroke = .23) +
  vertical_scales +
  annotate("segment", x = .5, xend = n_rows + .5,
           y = tissue_boundaries, yend = tissue_boundaries, linewidth = .35) +
  geom_vline(xintercept = n_positive + .5, linewidth = .6) +
  geom_segment(data = age_keys,
               aes(y = tissue_row - .31, yend = tissue_row + .31, colour = age_group),
               x = .23, xend = .23, linewidth = 1.1, inherit.aes = FALSE) +
  scale_colour_manual(name = "Age group (years)", values = age_colours, breaks = age_labels,
    guide = guide_legend(order = 3L, ncol = 1,
      theme = theme(legend.title.position = "top"),
      override.aes = list(linewidth = 1.6))) +
  scale_x_continuous(position = "bottom", breaks = seq_len(n_rows), labels = row_labels,
                     limits = x_limits, expand = expansion(mult = 0)) +
  scale_y_reverse(breaks = tissue_breaks, labels = tissue_names,
                  limits = c(n_age_rows + .5, .5), expand = expansion(mult = 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  mean_feature_legend_theme() +
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = "black", size = 10),
        axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1,
                                       margin = margin(t = 5)),
        axis.text.y.left = element_text(margin = margin(r = 5)),
        legend.position = "right", legend.justification.right = "center", legend.box = "vertical", legend.box.just = "left", legend.title = element_text(size = 10), legend.text = element_text(size = 9.5), legend.spacing.y = grid::unit(2, "pt"),
        plot.margin = margin(9, 12, 7, 10))

grDevices::pdf(file.path(out, "Fig4c_vertical.pdf"), width = 475/72, height = 405/72,
               bg = "white", encoding = "WinAnsi.enc")
layout <- ggplotGrob(vertical)
reference_layout <- ggplotGrob(vertical + labs(fill = "Mean elastic-net coefficient"))
legend_column <- layout$layout$l[layout$layout$name == "guide-box-right"]
layout$widths[legend_column] <- reference_layout$widths[legend_column]
panel <- layout$layout[layout$layout$name == "panel", ]
layout <- gtable::gtable_add_rows(layout, grid::unit(30, "pt"), pos = panel$t - 1L)
group_centres <- c(mean(seq_len(n_positive)), mean(seq.int(n_positive + 1L, n_rows)))
group_labels <- sprintf(c("(+) coefficient\nFeatures (%d)", "(-) coefficient\nFeatures (%d)"),
                        c(sum(f$enet_coef_mean > 0), sum(f$enet_coef_mean < 0)))
group_titles <- grid::textGrob(group_labels,
  x = grid::unit((group_centres - x_limits[1]) / diff(x_limits), "npc"),
  gp = grid::gpar(fontsize = 11.25, lineheight = .95))
layout <- gtable::gtable_add_grob(layout, group_titles, t = panel$t, l = panel$l,
                                 r = panel$r, clip = "off")
grid::grid.draw(layout)
dev.off()
