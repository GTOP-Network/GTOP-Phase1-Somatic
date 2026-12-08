script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
package <- dirname(dirname(normalizePath(script)))
source(file.path(package, "shared", "sul25_permutation.R"))
plot_sul25_permutation(
  file.path(package, "input", "S16ab"),
  file.path(package, "reproduced", "S16ab.pdf"),
  c("mixed_sign_raw", "mean_within_donor_z_range"),
  c("Donors with the same sign (%)", "Mean range of gap z scores"),
  percent = c(TRUE, FALSE), complement = c(TRUE, FALSE)
)
