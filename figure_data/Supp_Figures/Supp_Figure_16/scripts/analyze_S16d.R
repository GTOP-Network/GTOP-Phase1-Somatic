script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
package <- dirname(dirname(normalizePath(script)))
# Fig4e 的结果在主图目录下（S16d 复用）。优先本地，回退到 main_fig/Figure4
out <- file.path(package, "results/Fig4e/MAE")
if (!dir.exists(out)) {
  out <- file.path(dirname(dirname(package)), "main_fig/Figure4/results/Fig4e/MAE")
}
if (!dir.exists(out)) stop("Fig4e results not found; run main_fig/Figure4/scripts/Fig4e.R first")
donors <- read.csv(file.path(package, "input/S16c/analysis_donors.csv"))
scores <- read.csv(file.path(out, "heatmap_sd_annotations.csv"))
scores <- scores[is.finite(scores$sd_scaled), ]
stopifnot(nrow(donors) == 63L, nrow(scores) == 63L, !anyDuplicated(donors$donor),
          !anyDuplicated(scores$individual), setequal(donors$donor, scores$individual))
d <- merge(donors[c("donor", "age", "n_tissues")], scores, by.x = "donor", by.y = "individual")
gaps <- read.csv(file.path(out, "heatmap_mae_scaled_age_gaps.csv"))
sd_check <- tapply(gaps$gap_mae_units, gaps$donor, sd)
stopifnot(max(abs(sd_check[as.character(d$donor)] - d$sd_scaled)) < 1e-10, all(d$sd_scaled >= 0),
          all(table(gaps$donor)[as.character(d$donor)] == d$n_tissues))

# Inclusive 10-year windows with support inside and outside the window.
start <- seq.int(min(d$age), max(d$age) - 9L)
candidate <- outer(d$age, start, function(age, lower) age >= lower & age <= lower + 9L)
keep <- colSums(candidate) >= 8L & nrow(d) - colSums(candidate) >= 8L
start <- start[keep]
inside <- candidate[, keep, drop = FALSE]
group_n <- colSums(inside)
cv_stats <- function(y) {
  totals <- drop(crossprod(y, inside))
  means <- totals / group_n
  sd <- sqrt(pmax(0, (drop(crossprod(y^2, inside)) - totals^2/group_n) / (group_n - 1L)))
  stopifnot(all(means > 0))
  list(mean = means, sd = sd, cv = sd/means)
}
obs <- cv_stats(d$sd_scaled)
result <- data.frame(age_start = start, age_end = start + 9L,
                     donors_in_window = group_n, mean_donor_sd = obs$mean,
                     across_donor_sd = obs$sd, cv = obs$cv)

# Permute within strata of tissue count to preserve its relationship with age.
# Each draw searches every eligible window before recording its maximum CV.
strata <- split(seq_len(nrow(d)), d$n_tissues)
set.seed(20261123)
B <- 19999L
null <- replicate(B, {
  shuffled <- d$sd_scaled
  for (i in strata) shuffled[i] <- d$sd_scaled[i[sample.int(length(i))]]
  max(cv_stats(shuffled)$cv)
})
result$p_scan <- vapply(obs$cv, function(x) (1 + sum(null >= x - 1e-12))/(B + 1L), numeric(1))
result <- result[order(-result$cv, result$age_start), ]
write.csv(result, file.path(out, "across_donor_cv_10year_windows.csv"), row.names = FALSE)
print(head(result, 8L), row.names = FALSE)
cat("Windows:", nrow(result), "\n")
