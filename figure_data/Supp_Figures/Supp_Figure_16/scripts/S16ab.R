script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
package <- dirname(dirname(normalizePath(script)))
dir.create(file.path(package, "reproduced"), recursive = TRUE, showWarnings = FALSE)
source(file.path(package, "shared", "sul25_permutation.R"))
plot_sul25_permutation(
  file.path(package, "input", "S16ab"),
  file.path(package, "reproduced", "S16ab.pdf"),
  c("mixed_sign_raw", "mean_within_donor_mae_scaled_gap_range"),
  c("Donors with the same sign (%)", "Mean within-donor age-gap\nrange (MAE-scaled)"),
  percent = c(TRUE, FALSE), complement = c(TRUE, FALSE)
)
