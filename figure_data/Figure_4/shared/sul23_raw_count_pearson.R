plot_sul23_pearson <- function(package, panel, data_file, count_column, y_label, panel_title, expected_n, expected_donors, figure_name = NULL, pearson_label = "Pearson's r") {
  d <- read.delim(file.path(package, "input", panel, data_file))
  tissues <- read.delim(file.path(package, "input/S14b/tissues.tsv"))
  d$count <- d[[count_column]]
  n_donors <- length(unique(d$donor))
  stopifnot(nrow(d) == expected_n, n_donors == expected_donors,
            setequal(d$tissue_group, tissues$tissue_group),
            all(is.finite(d$count)), all(d$count >= 0), all(is.finite(d$age)),
            !anyNA(d$donor))
  d$tissue_group <- factor(d$tissue_group, levels = tissues$tissue_group)
  d$log_count <- log10(d$count + 1)
  fit <- lm(log_count ~ age + tissue_group, data = d, na.action = na.fail)
  design <- model.matrix(fit)
  stopifnot(fit$rank == ncol(design))
  covariance <- sandwich::vcovCL(fit, cluster = d$donor, type = "HC3")
  df <- n_donors - 1L
  critical <- qt(.975, df)
  slope <- unname(coef(fit)["age"])
  slope_se <- sqrt(covariance["age", "age"])
  age_residual <- resid(lm(age ~ tissue_group, data = d))
  count_residual <- resid(lm(log_count ~ tissue_group, data = d))
  r <- cor(age_residual, count_residual, method = "pearson")
  stopifnot(abs(slope * sd(age_residual) / sd(count_residual) - r) < 1e-12)
  p <- 2 * pt(-abs(slope / slope_se), df)
  stats <- data.frame(n_samples = nrow(d), n_donors = n_donors,
                      n_tissues = nlevels(d$tissue_group), partial_pearson_r = r,
                      donor_cluster_HC3_p = p, cluster_df = df,
                      log10_count_plus1_change_per_decade = 10 * slope,
                      slope_ci_lower_per_decade = 10 * (slope - critical * slope_se),
                      slope_ci_upper_per_decade = 10 * (slope + critical * slope_se))

  # The residualized slope equals the age coefficient in the tissue-adjusted model.
  d$age_residual <- age_residual
  d$count_residual <- count_residual
  age_grid <- sort(unique(c(seq(min(age_residual), max(age_residual), length.out = 100L), 0)))
  pred <- slope * age_grid
  margin <- critical * slope_se * abs(age_grid)
  line <- data.frame(age_residual = age_grid, pred = pred,
                     lower = pred - margin, upper = pred + margin)
  results <- file.path(package, "results", panel)
  dir.create(results, recursive = TRUE, showWarnings = FALSE)
  write.table(stats, file.path(results, "pearson_age_statistics.tsv"), sep = "\t", row.names = FALSE)
  write.table(line, file.path(results, "pearson_age_predictions.tsv"), sep = "\t", row.names = FALSE)

  d$panel <- panel_title
  labels <- data.frame(
    panel = d$panel[1], x = min(age_residual) - .035 * diff(range(age_residual)),
    r_label = sprintf("%s = %.2f", pearson_label, r),
    p_label = sprintf('italic(P)~"= %s"', format.pval(p, digits = 3))
  )
  plot <- ggplot2::ggplot(d, ggplot2::aes(age_residual, count_residual)) +
    ggplot2::geom_ribbon(data = line, ggplot2::aes(age_residual, ymin = lower, ymax = upper),
                         inherit.aes = FALSE, fill = "grey75", alpha = .4) +
    ggplot2::geom_line(data = line, ggplot2::aes(age_residual, pred), inherit.aes = FALSE,
                      colour = "grey25", linewidth = .65) +
    ggplot2::geom_point(ggplot2::aes(colour = tissue_group), size = 1.9, alpha = 0.6) +
    ggplot2::geom_text(data = labels, ggplot2::aes(x = x, y = Inf, label = r_label),
                      inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = 3.1) +
    ggplot2::geom_text(data = labels, ggplot2::aes(x = x, y = Inf, label = p_label),
                      inherit.aes = FALSE, parse = TRUE, hjust = 0, vjust = 2.65, size = 3.1) +
    ggplot2::scale_colour_manual(values = setNames(tissues$colour, tissues$tissue_group),
                                 breaks = tissues$tissue_group, labels = tissues$tissue_display,
                                 drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = seq(20, 80, 10), expand = ggplot2::expansion(mult = c(.06, .08))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.06, .22))) +
    ggplot2::facet_wrap(~panel) +
    ggplot2::labs(x = "Age residual (years)",
                  y = bquote(atop(log[10]*"("*.(y_label)*" + 1)", "residual")),
                  colour = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 3, byrow = TRUE)) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_rect(colour = "grey25", linewidth = .5),
                   strip.background = ggplot2::element_rect(fill = "white", colour = "grey25", linewidth = .5),
                   strip.text = ggplot2::element_text(face = "plain", size = 10),
                   axis.text = ggplot2::element_text(colour = "black"), legend.position = "bottom",
                   legend.text = ggplot2::element_text(size = 9),
                   legend.key.width = grid::unit(.8, "lines"))
  if (is.null(figure_name)) return(plot)
  out <- file.path(package, "reproduced", figure_name)
  dir.create(dirname(out), showWarnings = FALSE)
  grDevices::pdf(out, width = 3.8, height = 4, useDingbats = FALSE)
  on.exit(dev.off())
  print(plot)
  print(stats, row.names = FALSE)
}
