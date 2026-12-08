plot_sul25_permutation <- function(folder, output, metric, x_label, percent = FALSE, complement = rep(FALSE, length(metric))) {
  stopifnot(length(metric) %in% c(1L, 2L), length(x_label) == length(metric),
            length(percent) == length(metric), length(complement) == length(metric))
  paired <- length(metric) == 2L
  summary <- read.csv(file.path(folder, "summary.csv"), row.names = "statistic")
  null <- read.csv(file.path(folder, "null_distribution.csv"))
  stopifnot(nrow(null) == 1000L)
  n <- unique(summary$eligible_donors)
  stopifnot(length(n) == 1L)

  observed_color <- "#A03924"
  null_color <- "#A6B9C9"
  mean_color <- "#283E51"

  draw_panel <- function(metric, x_label, percent, complement) {
    stats <- summary[metric, ]
    scale <- if (percent) 100 else 1
    x <- null[[metric]] * scale
    observed <- stats$observed * scale
    perm_mean <- stats$null_mean * scale
    if (complement) {
      x <- scale - x
      observed <- scale - observed
      perm_mean <- scale - perm_mean
    }
    if (percent) {
      positions <- range(round(c(x, observed) * n / 100))
      bins <- (seq(positions[1] - 0.5, positions[2] + 0.5) * 100 / n)
      observed_label <- sprintf("%.1f%% vs %.1f%%", observed, perm_mean)
    } else {
      bin_width <- 0.025
      lower <- min(1.8, floor(min(x, observed) / bin_width) * bin_width)
      upper <- max(2.30, ceiling(max(x, observed) / bin_width) * bin_width)
      bins <- seq(lower, upper, by = bin_width)
      observed_label <- sprintf("%.3f vs %.3f", observed, perm_mean)
    }

    distribution <- hist(x, breaks = bins, plot = FALSE)
    limits <- range(c(bins, observed))
    ticks <- pretty(limits, n = 4)
    ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
    ceiling <- max(distribution$counts)
    plot(distribution, xlim = limits, ylim = c(0, ceiling * 1.1),
         main = "", xlab = "", ylab = "", axes = FALSE,
         col = null_color, border = "white", xaxs = "i", yaxs = "i")
    axis(1, at = ticks)
    axis(2, at = pretty(c(0, ceiling * 1.1), n = 4), las = 1)
    box(bty = "l")
    abline(v = perm_mean, col = mean_color, lty = 2, lwd = 1.15)
    abline(v = observed, col = observed_color, lwd = 1.6)
    mtext(sprintf("%s   |   P = %.3f", observed_label, stats$p_lower),
          side = 3, line = 1, cex = 0.83)
    mtext(x_label, side = 1, line = 2.3)
  }

  grDevices::pdf(output, width = if (paired) 5.0 else 3.0, height = if (paired) 2.0 else 2.5, pointsize = 9)
  if (paired) par(mfrow = c(1, 2))
  for (i in seq_along(metric)) {
    par(mar = c(if (paired) 5.65 else 6.15, 4.3, if (paired) 2.4 else 2.55, .85),
        mgp = c(2, .55, 0), tcl = -.25)
    draw_panel(metric[i], x_label[i], percent[i], complement[i])
    mtext("Permutations per bin", side = 2, line = 2.9, cex = .93)
  }
  par(fig = c(0, 1, 0, 0.19), mar = rep(0, 4), new = TRUE)
  plot.new()
  legend("center", legend = c("Observed", "Permutation mean", "Null distribution"),
         lty = c(1, 2, NA), pch = c(NA, NA, 15),
         col = c(observed_color, mean_color, null_color),
         lwd = c(1.6, 1.15, 0), bty = "n", horiz = TRUE, cex = 0.83)
  dev.off()
}
