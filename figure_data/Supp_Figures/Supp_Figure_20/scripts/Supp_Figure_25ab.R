
.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
package <- dirname(dirname(normalizePath(script)))
source(file.path(package, "input", "shared", "sul25_permutation.R"))
plot_sul25_permutation(
  file.path(package, "input", "Sul25_permutation"),
  file.path(package, "Supp_Figure_25ab.pdf"),
  c("mixed_sign_raw", "mean_within_donor_z_range"),
  c("Donors with the same sign (%)", "Mean range of gap z scores"),
  percent = c(TRUE, FALSE), complement = c(TRUE, FALSE)
)
