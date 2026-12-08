# Sourced by the affected plotting entry points when called with --mae.
out_dir <- file.path(PACKAGE, "reproduced")
result_dir <- file.path(PACKAGE, "results", KEY, "MAE")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

mae_gaps <- data.table::fread(file.path(PACKAGE, "input/Fig4e/donor_tissue_gap_RMSE.csv"))
stopifnot(nrow(mae_gaps) == 293L, !anyDuplicated(mae_gaps[, .(donor, tissue)]))
mae_gaps[, mae_years := mean(abs(predicted_age - age)), by = tissue]
stopifnot(all(is.finite(mae_gaps$mae_years)), all(mae_gaps$mae_years > 0))
mae_gaps[, gap_mae_units := mean_age_gap / mae_years]
stopifnot(all(is.finite(mae_gaps$gap_mae_units)))
mae_donor_sd <- mae_gaps[, .(sd_gap_mae = sd(gap_mae_units), n_tissues = .N, age = first(age)),
                         by = donor]

add_mae_scaled_outcome <- function(data) {
  index <- match(data$donor, mae_donor_sd$donor)
  stopifnot(!anyNA(index), all(data$n_tissues == mae_donor_sd$n_tissues[index]),
            all(data$age == mae_donor_sd$age[index]),
            all(is.finite(mae_donor_sd$sd_gap_mae[index])))
  data[, sd_gap_mae := mae_donor_sd$sd_gap_mae[index]]
  data
}
