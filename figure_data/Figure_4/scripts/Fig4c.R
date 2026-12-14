# Plot age-group feature z-scores and signed coefficients in the horizontal layout.

args0 <- commandArgs(trailingOnly = FALSE)
code_file <- normalizePath(sub('^--file=', '', grep('^--file=', args0, value = TRUE)[1]))
code_dir <- dirname(code_file)
if (basename(code_dir) == "helpers") code_dir <- dirname(code_dir)
PACKAGE <- dirname(code_dir)
KEY <- "Fig4c"
# The helper entry points reuse the same data preparation for alternate layouts.
vertical_panel <- identical(basename(code_file), "Fig4c_vertical.R")
main_panel <- vertical_panel || identical(basename(code_file), "Fig4c.R")
input_dir <- file.path(PACKAGE, 'input', KEY)
out_dir <- file.path(PACKAGE, 'reproduced')
result_dir <- file.path(PACKAGE, 'results', '02_Fig4c_integrated_heatmap')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!main_panel) dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(PACKAGE, 'shared/common.R'))
source(file.path(PACKAGE, "shared/mean_feature_zscore_legend.R"))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
model <- input_dir
out <- out_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- fread(file.path(model, 'clock_feature_matrix_updated_clr.csv'))
setnames(d, region_feature_name(names(d)))
stopifnot(all(c('sample', 'donor') %in% names(d)), !anyNA(d$donor))
f <- fread(file.path(model, 'tissue_feature_contributions_foldaggregated.csv'))
f[, feature := region_feature_name(feature)]
f[, direction := fifelse(enet_coef_mean > 0, 'Positive coefficient', 'Negative coefficient')]
f <- f[enet_coef_mean != 0]
f[feature_family %in% c('SBS96', 'TiTv'), feature_family := 'Mutational spectrum']
stopifnot(!anyDuplicated(f[, .(tissue, feature)]))
performance <- fread(file.path(model, 'donor_level_model_summary.csv'))
# Fig. 4b orders its tissue panels by full-precision donor-level Pearson r.
order_t <- if (main_panel) performance[order(-pearson_r), tissue] else performance$tissue
long <- rbindlist(lapply(order_t, function(ti) {
  features <- f[tissue == ti, feature]
  x <- copy(d[tissue == ti])
  x[, (features) := lapply(.SD, as.numeric), .SDcols = features]
  dt <- melt(x, id.vars = c('tissue', 'donor', 'age'), measure.vars = features, variable.name = 'feature', value.name = 'value', variable.factor = FALSE)
  dt <- dt[, .(age = first(age), value = mean(value)), by = .(tissue, donor, feature)]
  dt[, z := if (sd(value) > 0) (value - mean(value)) / sd(value) else 0, by = .(tissue, feature)]
  dt
}))
long <- merge(long, f[, .(tissue, feature, feature_family, direction, enet_coef_mean, enet_sign_consistency)], by = c('tissue', 'feature'))
stopifnot(
  is.numeric(long$age), all(is.finite(long$age)),
  long[, all(uniqueN(age) == 1L), by = .(tissue, donor)]$V1
)
age_labels <- c('<=49', '50–59', '>=60')
long[, age_group := cut(age, c(-Inf, 50, 60, Inf), labels = age_labels, right = FALSE)]
score <- long[, .(age = first(age), age_group = first(age_group), score = mean(z), n_features = .N), by = .(tissue, donor, feature_family, direction)]
summary <- score[, .(mean_z = mean(score), se = if (.N > 1) sd(score) / sqrt(.N) else NA_real_, n_donor = .N, n_features = first(n_features)), by = .(tissue, feature_family, direction, age_group)]
summary[, tissue := factor(tissue, levels = order_t)]
summary[, direction := factor(direction, levels = c('Positive coefficient', 'Negative coefficient'))]
if (!main_panel) {
  fwrite(f[, .(tissue, feature, feature_family, enet_coef_mean, direction, enet_sign_consistency)], file.path(result_dir, 'selected_features_coefficient_direction.csv'))
  fwrite(score, file.path(result_dir, 'direction_feature_donor_scores.csv'))
  fwrite(summary, file.path(result_dir, 'direction_feature_age_group_summary.csv'))
  counts <- unique(score[, .(tissue, donor, age_group)])[, .(n_donor = .N), by = .(tissue, age_group)]
  fwrite(counts, file.path(result_dir, 'age_group_donor_counts_50_59.csv'))
}
# Quantitative grid: tissue-specific age-group means, common diverging colour scale.
families <- c('Mutational spectrum', 'Genomic context', 'VAF summaries', 'Mutation counts', 'Mitochondrial')
directions <- c('Positive coefficient', 'Negative coefficient')
row_labels <- c(paste(families, '(+)'), paste(families, '(-)'))
summary[, row_label := paste(feature_family, ifelse(direction == 'Positive coefficient', '(+)', '(-)'))]
grid <- CJ(tissue = order_t, age_group = age_labels, row_label = row_labels, sorted = FALSE)
heat <- merge(grid, summary[, .(
  tissue = as.character(tissue), age_group = as.character(age_group),
  row_label, mean_z, se, n_donor, n_features
)], by = c('tissue', 'age_group', 'row_label'), all.x = TRUE, sort = FALSE)
heat[, tissue := factor(tissue, levels = order_t)]
heat[, age_group := factor(age_group, levels = age_labels)]
# Drop only rows lacking observations across every tissue and age group.
empty_rows <- heat[, .(all_missing = all(is.na(mean_z))), by = row_label][all_missing == TRUE, row_label]
if (!main_panel) {
  fwrite(
    data.table(row_label = empty_rows, reason = rep('No observed values across any tissue or age group', length(empty_rows))),
    file.path(result_dir, 'removed_all_missing_rows.csv')
  )
}
heat <- heat[!row_label %in% empty_rows]
row_labels <- row_labels[!row_labels %in% empty_rows]
n_rows <- length(row_labels)
n_negative <- sum(grepl('(-)', row_labels, fixed = TRUE))
heat[, row_label := factor(row_label, levels = rev(row_labels))]
stopifnot(sum(!is.na(heat$mean_z)) == nrow(summary), all(is.finite(summary$mean_z)))
limit <- max(abs(summary$mean_z))
# One continuous heatmap with three adjacent age columns per tissue.
heat[, column_index := (as.integer(tissue) - 1L) * 3L + as.integer(age_group)]
heat[, row_index := as.integer(row_label)]
tissue_labels <- data.table(
  column_index = seq_along(order_t) * 3 - 1,
  label = gsub(' ', '\n', tissue_abbreviate(gsub('_', ' ', order_t)))
)
axis_labels <- rev(row_labels)
positive_rows <- endsWith(axis_labels, "(+)")
positive_colour <- if (main_panel) "#CD4631" else "#9B2915"
negative_colour <- if (main_panel) "#81ADC8" else "#137078"
if (!main_panel) {
  axis_labels <- sprintf(
    "<span style='color:%s'>%s</span>",
    ifelse(positive_rows, positive_colour, negative_colour), axis_labels
  )
}
if (main_panel) {
  # Model coefficients are defined per tissue and feature, independent of age group.
  coefficients <- f[, .(mean_coefficient = mean(enet_coef_mean)),
    by = .(tissue, feature_family, direction)
  ]
  coefficients[, row_label := paste(
    feature_family,
    ifelse(direction == "Positive coefficient", "(+)", "(-)")
  )]
  dots <- merge(heat[is.finite(mean_z)], coefficients[, .(tissue, row_label, mean_coefficient)],
    by = c("tissue", "row_label"), all.x = TRUE, sort = FALSE
  )
  stopifnot(
    nrow(dots) == nrow(summary), all(is.finite(dots$mean_coefficient)),
    all((dots$mean_coefficient > 0) == endsWith(as.character(dots$row_label), "(+)"))
  )
  coef_limit <- max(abs(dots$mean_coefficient))
  cell_layer <- geom_point(
    data = dots, aes(fill = mean_coefficient, size = pmax(-2, pmin(2, mean_z))),
    shape = 21, colour = "#858585", stroke = 0.23
  )
  value_scales <- list(
    scale_fill_gradient2(
      low = negative_colour, mid = "#D1D1D1", high = positive_colour,
      midpoint = 0, limits = c(-coef_limit, coef_limit),
      name = "Mean elastic-net coefficient",
      guide = mean_feature_colourbar(title_position = "top", order = 1L)
    ),
    scale_radius(
      name = "Mean feature z-score", limits = c(-2, 2),
      range = c(0.8, 5.2), breaks = c(-2, 0, 2),
      transform = scales::transform_pseudo_log(sigma = 0.15),
      guide = guide_legend(
        order = 2, nrow = 1,
        theme = theme(legend.title.position = "top"),
        override.aes = list(fill = "grey70")
      )
    )
  )
  dot_dir <- file.path(PACKAGE, "results", KEY)
  dir.create(dot_dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(dots, file.path(dot_dir, "dotplot_source.csv"))
} else {
  cell_layer <- geom_tile(colour = "white", linewidth = .3, width = 1, height = 1)
  value_scales <- scale_fill_gradient2(
    low = '#50A2A7', mid = 'white', high = '#9B2915', midpoint = 0,
    limits = c(-limit, limit), na.value = '#E6E6E6', name = "Mean feature z-score",
    guide = mean_feature_colourbar(title_position = "top")
  )
}
if (vertical_panel) {
  source(file.path(code_dir, "helpers", "draw_Fig4c_vertical.R"), local = TRUE)
} else {
  panel_y_min <- if (main_panel) .12 else .5
  tissue_boundaries <- seq(3.5, length(order_t) * 3 - .5, by = 3)
  divider_layer <- if (main_panel) {
    geom_segment(
      data = data.table(column = tissue_boundaries),
      aes(x = column, xend = column, y = .5, yend = n_rows + .5),
      colour = "black", linewidth = .35, inherit.aes = FALSE
    )
  } else {
    geom_vline(xintercept = tissue_boundaries, colour = "black", linewidth = .35)
  }
  p <- ggplot(heat, aes(column_index, row_index, fill = mean_z)) +
    cell_layer +
    value_scales +
    divider_layer +
    {
      if (!main_panel) geom_hline(yintercept = n_negative + .5, colour = 'black', linewidth = .6)
    } +
    geom_text(
      data = tissue_labels, aes(
        x = column_index, y = n_rows + 1.48,
        label = label
      ),
      inherit.aes = FALSE, colour = "black", size = 3.1, lineheight = .95, vjust = .5
    ) +
    scale_x_continuous(
      breaks = seq_len(length(order_t) * 3),
      labels = if (main_panel) NULL else rep(age_labels, length(order_t)), expand = expansion(mult = 0),
      limits = c(.5, length(order_t) * 3 + .5)
    ) +
    scale_y_continuous(
      breaks = seq_along(row_labels), labels = axis_labels,
      expand = expansion(mult = 0), limits = c(panel_y_min, n_rows + 2.38)
    ) +
    labs(x = if (main_panel) NULL else "Age group (years)", y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(colour = 'black', size = 9), axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1),
      axis.text.y.left = ggtext::element_markdown(size = 9, colour = 'black'),
      axis.title = element_text(face = 'plain', colour = 'black', size = 10),
      legend.title = element_text(face = 'plain', size = 10), legend.text = element_text(size = 9),
      plot.caption = element_text(size = 9, hjust = 0)
    )
  if (main_panel) {
    age_colours <- setNames(c("#50A2A7", "#C28F21", "#9B2915"), age_labels)
    age_keys <- data.table(
      column = seq_len(length(order_t) * 3L),
      age_group = rep(age_labels, length(order_t))
    )
    p <- p +
      geom_segment(
        data = age_keys, aes(
          x = column - .31, xend = column + .31,
          y = .36, yend = .36, colour = age_group
        ),
        linewidth = 1.1, inherit.aes = FALSE
      ) +
      scale_colour_manual(
        name = "Age group (years)", values = age_colours, breaks = age_labels,
        guide = guide_legend(
          order = 3, nrow = 1,
          theme = theme(legend.title.position = "top"),
          override.aes = list(linewidth = 1.6)
        )
      )
  }
  figure_name <- if (main_panel) "Fig4c.pdf" else "Fig4c_integrated_heatmap.pdf"
  grDevices::pdf(file.path(out, figure_name), width = 7.6, height = 3.8, bg = 'white', encoding = 'WinAnsi.enc')
  if (main_panel) {
    layout <- ggplotGrob(p + mean_feature_legend_theme() +
      theme(legend.justification.bottom = "center", legend.box.just = "center"))
    left_axis <- layout$layout[layout$layout$name == "axis-l", "l"]
    stopifnot(length(left_axis) == 1L, any(positive_rows), any(!positive_rows))
    layout <- gtable::gtable_add_cols(layout, grid::unit(12, "mm"), pos = left_axis - 1L)
    panel_layout <- layout$layout[layout$layout$name == "panel", ]
    y_centres <- c(mean(which(positive_rows)), mean(which(!positive_rows)))
    y_npc <- (y_centres - panel_y_min) / (n_rows + 2.38 - panel_y_min)
    block_titles <- grid::textGrob(
      sprintf(
        c("(+) coefficient\nFeatures (%d)", "(-) coefficient\nFeatures (%d)"),
        c(sum(f$enet_coef_mean > 0), sum(f$enet_coef_mean < 0))
      ),
      x = grid::unit(4, "mm"), y = grid::unit(y_npc, "npc"), rot = 90,
      gp = grid::gpar(col = "black", fontsize = 10.5, lineheight = 0.95)
    )
    layout <- gtable::gtable_add_grob(layout, block_titles,
      t = panel_layout$t,
      b = panel_layout$b, l = left_axis,
      clip = "off", name = "coefficient-block-labels"
    )
    # Span the category labels and the dot matrix at the block boundary.
    divider_y <- (n_negative + .5 - panel_y_min) / (n_rows + 2.38 - panel_y_min)
    y_position <- grid::unit(divider_y, "npc")
    divider <- grid::segmentsGrob(
      x0 = grid::unit(0, "npc"), x1 = grid::unit(1, "npc"),
      y0 = y_position, y1 = y_position,
      gp = grid::gpar(col = "black", lwd = 1.6)
    )
    layout <- gtable::gtable_add_grob(layout, divider,
      t = panel_layout$t, b = panel_layout$b,
      l = left_axis + 1L, r = panel_layout$r,
      name = "coefficient-block-divider"
    )
    grid::grid.draw(layout)
  } else {
    print(p + mean_feature_legend_theme())
  }
  dev.off()
  if (!main_panel) {
    fwrite(heat, file.path(result_dir, 'heatmap_source.csv'))
    jsonlite::write_json(
      list(
        tissue_order = order_t, families = families, features = nrow(f),
        rows = 'feature family and coefficient direction', removed_all_missing_rows = empty_rows, columns = 'tissue x age group', fill = 'mean feature z-score',
        colour_limits = c(-limit, limit), missing = 'grey; absent feature selections or donors',
        aggregation = 'within-tissue feature z-scores; donor mean within family and coefficient direction; age-group mean across donors',
        uncertainty = 'SE retained in source data; not displayed in heatmap'
      ),
      file.path(result_dir, 'heatmap_manifest.json'),
      pretty = TRUE, auto_unbox = TRUE
    )
    # Exact-age version of the same family scores. Tile only observed tissue-by-age cells.
    exact <- score[, .(
      mean_z = mean(score), se = if (.N > 1) sd(score) / sqrt(.N) else NA_real_,
      n_donor = .N, n_features = first(n_features)
    ),
    by = .(tissue, age, feature_family, direction)
    ]
    fwrite(exact, file.path(result_dir, "direction_feature_exact_age_summary.csv"))
    exact[, row_label := paste(feature_family, ifelse(direction == "Positive coefficient", "(+)", "(-)"))]
    exact_grid <- unique(score[, .(tissue, age)])[, .(row_label = row_labels), by = .(tissue, age)]
    exact_tiles <- merge(exact_grid, exact, by = c("tissue", "age", "row_label"), all.x = TRUE)
    stopifnot(sum(is.finite(exact_tiles$mean_z)) == nrow(exact))
    exact_tiles[, tissue := factor(tissue, levels = order_t)]
    exact_tiles[, row_index := match(row_label, rev(row_labels))]
    exact_limit <- max(abs(exact$mean_z))
    exact_plot <- ggplot(exact_tiles, aes(age, row_index, fill = mean_z)) +
      geom_tile(width = 0.95, height = 1) +
      geom_hline(yintercept = n_negative + 0.5, linewidth = 0.35) +
      facet_wrap(~tissue,
        ncol = 3,
        labeller = labeller(tissue = function(x) tissue_abbreviate(gsub("_", " ", x)))
      ) +
      scale_fill_gradient2(
        low = "#50A2A7", mid = "white", high = "#9B2915",
        limits = c(-exact_limit, exact_limit), na.value = "#E6E6E6",
        name = "Mean feature z-score", guide = mean_feature_colourbar()
      ) +
      scale_x_continuous(breaks = seq(20, 70, 10), expand = expansion(add = 0.4)) +
      scale_y_continuous(
        breaks = seq_along(row_labels), labels = rev(row_labels),
        limits = c(0.5, length(row_labels) + 0.5), expand = expansion(mult = 0)
      ) +
      labs(
        x = "Age (years)", y = NULL,
        caption = "Tiles show mean donor scores at each observed age.\nGrey at an observed age indicates no selected features."
      ) +
      theme_minimal(base_size = 9) +
      theme(
        panel.grid = element_blank(), panel.border = element_rect(
          fill = NA, colour = "grey65",
          linewidth = 0.3
        ),
        axis.text = element_text(colour = "black", size = 8),
        axis.title = element_text(face = "plain", colour = "black"),
        strip.text = element_text(face = "plain", colour = "black"),
        legend.title = element_text(face = "plain"),
        plot.caption = element_text(hjust = 0)
      )
    grDevices::pdf(file.path(out, "Fig4c_integrated_heatmap_restored.pdf"), width = 8, height = 6.4)
    print(exact_plot + mean_feature_legend_theme())
    dev.off()
  }
}
