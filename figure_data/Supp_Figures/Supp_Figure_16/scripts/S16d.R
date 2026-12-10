script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
package <- dirname(dirname(normalizePath(script)))
dir.create(file.path(package, "reproduced"), recursive = TRUE, showWarnings = FALSE)
# Fig4e 结果在主图目录下（S16d 复用）。优先本地，回退到 main_fig/Figure4
results <- file.path(package, "results/Fig4e/MAE")
if (!dir.exists(results)) {
  results <- file.path(dirname(dirname(package)), "main_fig/Figure4/results/Fig4e/MAE")
}
if (!dir.exists(results)) stop("Fig4e results not found; run main_fig/Figure4/scripts/Fig4e.R first")
d <- read.csv(file.path(results, "across_donor_cv_10year_windows.csv"))
d <- d[order(d$age_start), ]
stopifnot(all(diff(d$age_start) == 1), all(d$age_end - d$age_start == 9),
          all(d$donors_in_window >= 8), all(abs(d$cv - d$across_donor_sd / d$mean_donor_sd) < 1e-12))
d$midpoint <- (d$age_start + d$age_end) / 2
# Resample donors within each fixed window for pointwise percentile intervals.
donors <- read.csv(file.path(package, "input/S16c/analysis_donors.csv"))
scores <- read.csv(file.path(results, "heatmap_sd_annotations.csv"))
scores <- scores[is.finite(scores$sd_scaled), ]
stopifnot(nrow(donors) == 63L, !anyDuplicated(donors$donor), !anyDuplicated(scores$individual),
          setequal(donors$donor, scores$individual))
donors$sd_scaled <- scores$sd_scaled[match(donors$donor, scores$individual)]
set.seed(20261124)
B <- 10000L
bounds <- vapply(seq_len(nrow(d)), function(i) {
  x <- donors$sd_scaled[donors$age >= d$age_start[i] & donors$age <= d$age_end[i]]
  n <- length(x)
  stopifnot(n == d$donors_in_window[i], abs(sd(x) / mean(x) - d$cv[i]) < 1e-12)
  draws <- matrix(sample(x, n * B, replace = TRUE), nrow = n)
  mu <- colMeans(draws)
  variance <- pmax(0, (colSums(draws^2) - n*mu^2) / (n - 1))
  stopifnot(all(mu > 0))
  unname(quantile(sqrt(variance) / mu, c(.025, .975)))
}, numeric(2))
d$cv_ci_low <- bounds[1, ]
d$cv_ci_high <- bounds[2, ]
write.csv(d[c("age_start", "age_end", "donors_in_window", "cv", "cv_ci_low", "cv_ci_high")],
          file.path(results, "across_donor_cv_pointwise_intervals.csv"), row.names = FALSE)
peak <- d[which.max(d$cv), ]
line_colour <- "#245D77"
highlight <- "#AD493B"
x_range <- range(d$midpoint) + c(-.6, .6)

grDevices::pdf(file.path(package, "reproduced/S16d.pdf"),
               width = 4, height = 2.9, useDingbats = FALSE)
layout(matrix(c(1, 2), ncol = 1), heights = c(1.85, 1.05))
par(mar = c(.7, 4.1, .75, 1), mgp = c(2.45, .65, 0), tcl = -.25, las = 1,
    col.axis = "black", col.lab = "black", cex.axis = .86, cex.lab = .92)
cv_ylim <- 100 * range(c(d$cv_ci_low, d$cv_ci_high, d$cv))
cv_ylim[2] <- cv_ylim[2] + 4
plot(d$midpoint, 100*d$cv, type = "n", xlim = x_range, ylim = cv_ylim,
     xlab = "", ylab = "Across-donor CV (%)", xaxt = "n", yaxt = "n", bty = "l")
axis(2, at = pretty(cv_ylim, n = 4))
polygon(c(d$midpoint, rev(d$midpoint)), 100*c(d$cv_ci_low, rev(d$cv_ci_high)),
        col = "#DEEAF0", border = NA)
abline(v = peak$midpoint, col = "grey75", lwd = .7, lty = 2)
lines(d$midpoint, 100*d$cv, col = line_colour, lwd = 1.75)
points(d$midpoint, 100*d$cv, pch = 16, col = line_colour, cex = .55)
points(peak$midpoint, 100*peak$cv, pch = 21, bg = highlight, col = "white", cex = 1.25)
text(peak$midpoint, 100*peak$cv + 4,
     sprintf("%d-%d years  %.1f%%", peak$age_start, peak$age_end, 100*peak$cv),
     cex = .76, col = highlight)
legend("topleft", inset = .01, legend = "Pointwise 95% CI", fill = "#DEEAF0",
       border = NA, cex = .72, bty = "n")

par(mar = c(3.1, 4.1, .15, 1))
plot(d$midpoint, d$donors_in_window, type = "n", xlim = x_range, ylim = c(0, 32),
     xlab = "", ylab = "Donors", xaxt = "n", yaxt = "n",
     bty = "l", yaxs = "i")
rect(d$midpoint - .33, 0, d$midpoint + .33, d$donors_in_window, border = NA,
     col = ifelse(d$midpoint == peak$midpoint, highlight, "#9BB1BC"))
axis(1, at = seq(45, 65, 5))
title(xlab = "Age at window midpoint (years)", line = 1.85)
axis(2, at = c(0, 15, 30), gap.axis = .1)
dev.off()
