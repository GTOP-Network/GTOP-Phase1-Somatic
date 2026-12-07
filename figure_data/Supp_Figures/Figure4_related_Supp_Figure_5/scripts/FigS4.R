#!/usr/bin/env Rscript
# Portable rendering from the packaged inputs.
.source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
.file_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
.script_file <- if (length(.source_files)) tail(.source_files, 1)[[1]] else sub("^--file=", "", .file_arg[[1]])
.script_file <- normalizePath(.script_file, mustWork=TRUE)

source(file.path(dirname(.script_file), "..", "common.R"))
.paths <- figure_paths(.script_file, "FigS4")
input_dir <- .paths$input
out_dir <- .paths$output
result_dir <- .paths$results
# Compare the independent EN-only remove_DSA_unique model with today's
# keep_tissue_shared EN-only baseline. Writes source tables and the paired
# two-panel Pearson-r/MAE figure under the date-specific comparison folder.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

root <- input_dir
n_boot <- 5000L
seed <- 20261009L
scenarios <- c("keep_tissue_shared", "remove_DSA_unique")
scenario_labels <- c(
  keep_tissue_shared = "All SNVs",
  remove_DSA_unique = "Remove DSA-unique"
)
scenario_cols <- c(keep_tissue_shared = "#212F6B", remove_DSA_unique = "#FC7753")
tissue_labels <- c(
  Adrenal_Gland = "Adrenal gland", Gallbladder = "Gallbladder",
  Heart = "Heart", Liver = "Liver", Lung = "Lung", Muscle = "Muscle",
  Pancreas = "Pancreas", Skin = "Skin", Whole_Blood = "Whole blood"
)
tissues <- c("Adrenal_Gland", "Gallbladder", "Heart", "Liver", "Lung",
             "Muscle", "Pancreas", "Skin", "Whole_Blood")

scenario_names <- c("keep_tissue_shared", "remove_DSA_unique")
model_dirs <- setNames(file.path(root, scenario_names, "model"), scenario_names)
prediction_paths <- setNames(file.path(model_dirs, "oof_predictions.csv"), scenario_names)
performance_paths <- setNames(file.path(model_dirs, "performance_complete.csv"), scenario_names)
if (!all(file.exists(prediction_paths)) || !all(file.exists(performance_paths))) {
  stop("Both dated EN-only model outputs must exist before comparing scenarios")
}

read_donor_predictions <- function(path, scenario) {
  dt <- fread(path)
  required <- c("sample", "tissue", "true_age", "donor", "predicted_age_enet")
  if (!all(required %in% names(dt))) {
    stop("Missing EN-only OOF columns in ", path)
  }
  if (nrow(dt) != 322L || anyDuplicated(dt[, .(sample, tissue)]) ||
      any(!is.finite(dt$predicted_age_enet))) {
    stop("Invalid EN-only OOF cohort in ", path)
  }
  dt[, .(true_age = true_age[1], predicted_age = mean(predicted_age_enet),
         n_samples = .N), by = .(tissue, donor)][, scenario := scenario][]
}

donor_sets <- setNames(lapply(scenario_names, function(s) {
  read_donor_predictions(prediction_paths[[s]], s)
}), scenario_names)
base <- copy(donor_sets[["keep_tissue_shared"]])
scenario <- copy(donor_sets[["remove_DSA_unique"]])
if (!setequal(unique(base$tissue), tissues) || !setequal(unique(scenario$tissue), tissues)) {
  stop("Expected the same nine tissues in both EN-only predictions")
}
paired <- merge(
  base[, .(tissue, donor, true_keep = true_age, pred_keep = predicted_age,
           n_samples_keep = n_samples)],
  scenario[, .(tissue, donor, true_remove = true_age, pred_remove = predicted_age,
               n_samples_remove = n_samples)],
  by = c("tissue", "donor"), all = TRUE, sort = TRUE
)
if (anyNA(paired) || nrow(paired) != 293L ||
    any(paired$true_keep != paired$true_remove) ||
    any(paired$n_samples_keep != paired$n_samples_remove)) {
  stop("Scenario predictions are not paired on identical tissue/donor samples")
}
paired[, true_age := true_keep]
fwrite(paired, file.path(result_dir, "en_only_paired_donor_predictions.csv"))

# Copy each model's per-tissue point estimates and donor-bootstrap 95% CIs.
read_performance <- function(path, scenario_name) {
  dt <- fread(path)
  dt <- dt[unit == "donor" & component == "Elastic_Net"]
  if (nrow(dt) != length(tissues) || !setequal(dt$tissue, tissues)) {
    stop("Expected nine donor-level EN-only metric rows in ", path)
  }
  dt[, `:=`(scenario = scenario_name, component = "EN_only")]
  dt
}
perf <- rbindlist(lapply(scenario_names, function(s) {
  read_performance(performance_paths[[s]], s)
}), use.names = TRUE, fill = TRUE)
fwrite(perf, file.path(result_dir, "filter_comparison_by_tissue.csv"))

metric <- function(pred, truth) {
  c(pearson_r = cor(pred, truth), mae = mean(abs(pred - truth)))
}
p_two_sided <- function(x) {
  2 * (min(sum(x <= 0, na.rm = TRUE), sum(x >= 0, na.rm = TRUE)) + 1) /
    (sum(is.finite(x)) + 1)
}
p_normal <- function(point, draws) {
  se <- sd(draws, na.rm = TRUE)
  if (!is.finite(se) || se == 0) return(if (point == 0) 1 else NA_real_)
  2 * pnorm(-abs(point) / se)
}
ci <- function(x) unname(quantile(x, c(0.025, 0.975), na.rm = TRUE))

set.seed(seed)
delta_rows <- vector("list", length(tissues))
for (i in seq_along(tissues)) {
  ti <- tissues[[i]]
  d <- paired[tissue == ti][order(donor)]
  n <- nrow(d)
  d_r <- d_mae <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    ix <- sample.int(n, n, replace = TRUE)
    d_r[[b]] <- cor(d$pred_remove[ix], d$true_age[ix]) -
      cor(d$pred_keep[ix], d$true_age[ix])
    d_mae[[b]] <- mean(abs(d$pred_remove[ix] - d$true_age[ix])) -
      mean(abs(d$pred_keep[ix] - d$true_age[ix]))
  }
  point_remove <- metric(d$pred_remove, d$true_age)
  point_keep <- metric(d$pred_keep, d$true_age)
  point <- point_remove - point_keep
  ci_r <- ci(d_r); ci_mae <- ci(d_mae)
  delta_rows[[i]] <- data.table(
    tissue = ti, scenario = "remove_DSA_unique", n_donor = n,
    pearson_r = point[["pearson_r"]], pearson_ci_low = ci_r[[1]],
    pearson_ci_high = ci_r[[2]], pearson_p = p_two_sided(d_r),
    pearson_p_norm = p_normal(point[["pearson_r"]], d_r),
    mae = point[["mae"]], mae_ci_low = ci_mae[[1]], mae_ci_high = ci_mae[[2]],
    mae_p = p_two_sided(d_mae), mae_p_norm = p_normal(point[["mae"]], d_mae)
  )
}
delta <- rbindlist(delta_rows)
delta[, `:=`(pearson_fdr = p.adjust(pearson_p, "BH"),
             mae_fdr = p.adjust(mae_p, "BH"))]
prob_cols <- c("pearson_p", "pearson_p_norm", "mae_p", "mae_p_norm",
               "pearson_fdr", "mae_fdr")
delta[, (prob_cols) := lapply(.SD, function(x) sprintf("%.4e", x)),
      .SDcols = prob_cols]
fwrite(delta, file.path(result_dir, "filter_performance_delta_vs_keep_tissue_shared.csv"))

# Tissue-stratified paired bootstrap across all 293 tissue/donor records, resampling all tissues of each donor together.
base_all <- paired[, .(tissue, donor, true_age = true_keep, pred = pred_keep)]
scenario_all <- paired[, .(tissue, donor, true_age = true_remove, pred = pred_remove)]
donor_ids <- unique(base_all$donor)
ix_by_donor <- lapply(donor_ids, function(di) which(base_all$donor == di))
macro_r <- macro_mae <- numeric(n_boot)
for (b in seq_len(n_boot)) {
  sampled_donors <- sample.int(length(ix_by_donor), length(ix_by_donor), replace = TRUE)
  ix <- unlist(ix_by_donor[sampled_donors], use.names = FALSE)
  macro_r[[b]] <- cor(scenario_all$pred[ix], scenario_all$true_age[ix]) -
    cor(base_all$pred[ix], base_all$true_age[ix])
  macro_mae[[b]] <- mean(abs(scenario_all$pred[ix] - scenario_all$true_age[ix])) -
    mean(abs(base_all$pred[ix] - base_all$true_age[ix]))
}
point_remove <- metric(scenario_all$pred, scenario_all$true_age)
point_keep <- metric(base_all$pred, base_all$true_age)
point <- point_remove - point_keep
ci_r <- ci(macro_r); ci_mae <- ci(macro_mae)
macro <- data.table(
  scenario = "remove_DSA_unique", n_donor_total = nrow(paired),
  n_unique_donors = uniqueN(paired$donor),
  pearson_r = point[["pearson_r"]], pearson_ci_low = ci_r[[1]],
  pearson_ci_high = ci_r[[2]], pearson_p = p_two_sided(macro_r),
  pearson_p_norm = p_normal(point[["pearson_r"]], macro_r),
  mae = point[["mae"]], mae_ci_low = ci_mae[[1]], mae_ci_high = ci_mae[[2]],
  mae_p = p_two_sided(macro_mae), mae_p_norm = p_normal(point[["mae"]], macro_mae)
)
macro_prob <- c("pearson_p", "pearson_p_norm", "mae_p", "mae_p_norm")
macro[, (macro_prob) := lapply(.SD, function(x) sprintf("%.4e", x)),
      .SDcols = macro_prob]
fwrite(macro, file.path(result_dir, "filter_performance_delta_vs_keep_macro.csv"))

# Match the previous two-panel line-and-ribbon design.
scenario_levels <- c("keep_tissue_shared", "remove_DSA_unique")
scenario_labels <- c(keep_tissue_shared = "All SNVs", remove_DSA_unique = "Remove DSA-unique")
scenario_cols <- c(keep_tissue_shared = "#212F6B", remove_DSA_unique = "#FC7753")
tissue_names <- c(Adrenal_Gland = "Adrenal gland", Gallbladder = "Gallbladder",
                  Heart = "Heart", Liver = "Liver", Lung = "Lung", Muscle = "Muscle",
                  Pancreas = "Pancreas", Skin = "Skin", Whole_Blood = "Whole blood")
perf[, scenario := factor(scenario, levels = scenario_levels)]
order_t <- delta[order(pearson_r), tissue]
perf[, tissue := factor(tissue, levels = order_t)]
macro[, `:=`(pearson_r = as.numeric(pearson_r), mae = as.numeric(mae),
             pearson_p_norm = as.numeric(pearson_p_norm), mae_p_norm = as.numeric(mae_p_norm))]
fmt_p <- function(p) formatC(p, format = "e", digits = 2)
ann_r <- paste0(sprintf("Overall Delta r = %+.3f", macro$pearson_r),
                "\np = ", fmt_p(macro$pearson_p_norm))
ann_mae <- paste0(sprintf("Overall Delta MAE = %+.2f", macro$mae),
                  "\np = ", fmt_p(macro$mae_p_norm))

make_panel <- function(value_col, ci_lo, ci_hi, y_title, label) {
  panel_dt <- perf[, .(tissue, scenario, value = get(value_col),
                       lo = get(ci_lo), hi = get(ci_hi))]
  yr <- range(c(panel_dt$lo, panel_dt$hi))
  ggplot(panel_dt, aes(tissue, value, group = scenario, colour = scenario)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = scenario), colour = NA,
                alpha = 0.18, show.legend = FALSE) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.4) +
    annotate("text", x = levels(panel_dt$tissue)[[1]],
             y = yr[[1]] - 0.02 * diff(yr), label = label,
             hjust = 0, vjust = 1, size = 3, colour = "black", lineheight = .95) +
    scale_colour_manual(values = scenario_cols, labels = scenario_labels, drop = FALSE) +
    scale_fill_manual(values = scenario_cols, drop = FALSE) +
    scale_x_discrete(labels = unname(tissue_names[levels(perf$tissue)]), drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(.22, .04))) +
    labs(x = NULL, y = y_title, colour = NULL, title = y_title) +
    theme_bw(base_size = 11) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.title = element_text(face = "plain", colour = "black", size = 10.5, hjust = .5),
          axis.title = element_text(face = "plain", colour = "black", size = 11),
          axis.text.x = element_text(face = "plain", colour = "black", size = 9,
                                     angle = 30, hjust = 1),
          axis.text.y = element_text(face = "plain", colour = "black", size = 10),
          axis.ticks = element_line(colour = "black", linewidth = .35),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = .35),
          legend.position = "bottom",
          legend.text = element_text(face = "plain", colour = "black", size = 9.5),
          plot.margin = margin(8, 10, 8, 8))
}
p_r <- make_panel("pearson_r", "pearson_ci_low", "pearson_ci_high", "Pearson r", ann_r)
p_mae <- make_panel("mae", "mae_ci_low", "mae_ci_high", "MAE (years)", ann_mae)
caption <- paste0(
  "322 samples, 68 donors; fixed Full features/counts; EN independently retuned.\n",
  "Ribbons: 95% donor-bootstrap CIs. Overall: paired donor-cluster bootstrap (5,000 draws)."
)

p <- wrap_plots(list(p_r, p_mae), ncol = 2, guides = "collect") +
  plot_annotation(caption = NULL,
    theme = theme(legend.position = "bottom",
                  plot.caption = element_text(face = "plain", colour = "black",
                                              size = 8.3, hjust = 0, margin = margin(t = 1, b = 5))))
grDevices::pdf(file.path(out_dir,
  "FigS4.pdf"),
  width = 7, height = 3.5, useDingbats = FALSE, bg = "white")
print(p)
grid::grid.text("d", x = grid::unit(.012, "npc"), y = grid::unit(.97, "npc"),
                just = c("left", "top"), gp = grid::gpar(fontsize = 15, fontface = "bold"))
dev.off()

cat("Saved FigS4 and paired bootstrap statistics.\n")
