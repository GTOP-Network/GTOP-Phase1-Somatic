#!/usr/bin/env Rscript
options(device=function(...) grDevices::pdf(file=tempfile(fileext=".pdf"),...))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork); library(jsonlite)})

args <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE)[1]))
figure_dir <- normalizePath(file.path(dirname(script), ".."))
input_dir <- file.path(figure_dir, "input/S15e")
output_dir <- file.path(figure_dir, "reproduced")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
result_dir <- file.path(figure_dir, "results/S15e")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
d <- fread(file.path(input_dir, "rfe_union_random_performance.csv"))
target <- d[model == "RFE_SBS96_union"]
random <- d[model == "Random_matched_non_SBS"]
stopifnot(nrow(target) == 9L, nrow(random) == 9L * 200L,
          all(random[, .N, by = tissue]$N == 200L),
          !anyDuplicated(d[, .(model, tissue, replicate)]))

stats <- random[, .(
  n_random = .N,
  random_r_median = median(pearson_r), random_r_min = min(pearson_r), random_r_max = max(pearson_r),
  random_mae_median = median(mae), random_mae_min = min(mae), random_mae_max = max(mae),
  n_random_r_le_target = sum(pearson_r <= target$pearson_r[match(tissue, target$tissue)]),
  n_random_mae_ge_target = sum(mae >= target$mae[match(tissue, target$tissue)])
), by = tissue]
stats <- merge(stats, target[, .(tissue, target_r = pearson_r, target_mae = mae,
                                n_donor, n_sample, n_target_delete,
                                n_random_non_sbs_delete, n_random_unselected_sbs_delete)],
               by = "tissue", all.x = TRUE)
stats[, `:=`(
  delta_r_target_minus_random_median = target_r - random_r_median,
  delta_mae_target_minus_random_median = target_mae - random_mae_median,
  p_r_target_lower = (1 + n_random_r_le_target) / (n_random + 1),
  p_mae_target_higher = (1 + n_random_mae_ge_target) / (n_random + 1),
  r_delta_low = target_r - random_r_max,
  r_delta_high = target_r - random_r_min,
  mae_delta_low = target_mae - random_mae_max,
  mae_delta_high = target_mae - random_mae_min
)]
setorder(stats, delta_r_target_minus_random_median)
fwrite(stats, file.path(result_dir, "rfe_sbs96_union_random_statistics.csv"))

p_values <- sort(unique(c(stats$p_r_target_lower, stats$p_mae_target_higher)))
deletion_colour <- scale_colour_gradient(
  name = "Features deleted",
  low = "#E7A98F", high = "#9B2915", breaks = c(2, 10, 18),
  guide = guide_colourbar(order = 1, barheight = grid::unit(42, "pt"))
)
p_size <- scale_size_continuous(
  name = "p-value", range = c(2.2, 4.8),
  trans = "reverse", limits = rev(range(p_values)), breaks = p_values,
  labels = function(x) ifelse(x < 0.005, "<0.005", ifelse(x > 0.05, ">0.05", sprintf("%.5f", x))),
  guide = guide_legend(order = 2, override.aes = list(colour = "grey40"))
)

label_map <- setNames(gsub("_", " ", stats$tissue), stats$tissue)
stats[, tissue := factor(tissue, levels = rev(stats$tissue))]
base_theme <- theme_classic(base_size = 10) + theme(
  plot.title = element_text(face = "plain", colour = "black", size = 12),
  axis.title = element_text(face = "plain", colour = "black", size = 10.5),
  axis.text = element_text(face = "plain", colour = "black", size = 9.5),
  legend.title = element_text(face = "plain", colour = "black", size = 9),
  legend.text = element_text(face = "plain", colour = "black", size = 8)
)

p_r <- ggplot(stats, aes(y = tissue)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = .4) +
  geom_segment(aes(x = r_delta_low, xend = r_delta_high, yend = tissue), colour = "grey60", linewidth = 1) +
  geom_point(aes(x = delta_r_target_minus_random_median, colour = n_target_delete, size = p_r_target_lower)) +
  deletion_colour + p_size +
  scale_y_discrete(labels = label_map) +
  scale_x_continuous(expand = expansion(mult = c(.08, .24))) +
  labs(title = "Pearson r effect", x = expression(Delta * "Pearson r"), y = NULL) +
  base_theme + theme(
    axis.line.y = element_line(colour = "black", linewidth = .4),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(margin = margin(r = 7))
  )

p_mae <- ggplot(stats, aes(y = tissue)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = .4) +
  geom_segment(aes(x = mae_delta_low, xend = mae_delta_high, yend = tissue), colour = "grey60", linewidth = 1) +
  geom_point(aes(x = delta_mae_target_minus_random_median, colour = n_target_delete, size = p_mae_target_higher)) +
  deletion_colour + p_size +
  scale_y_discrete(labels = label_map) +
  scale_x_continuous(expand = expansion(mult = c(.08, .24))) +
  labs(title = "MAE effect", x = expression(Delta * "MAE (years)"), y = NULL) +
  base_theme + theme(axis.text.y = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank())

figure <- wrap_plots(p_r, p_mae, ncol = 2, guides = "collect") +
  plot_annotation(title = "RFE-selected SBS96 deletion versus matched random deletion") &
  theme(legend.position = "right", plot.title = element_text(face = "plain", colour = "black", size = 13))

pdf_name <- "S15d.pdf"
grDevices::pdf(file.path(output_dir, pdf_name), width = 6.8, height = 3.4, bg = "white")
print(figure)
dev.off()
for (i in seq_len(nrow(stats))) {
  ti <- as.character(stats$tissue[i])
  null <- random[tissue == ti]
  stopifnot(abs(stats$p_r_target_lower[i] - (1 + sum(null$pearson_r <= stats$target_r[i])) / 201) < 1e-12,
            abs(stats$p_mae_target_higher[i] - (1 + sum(null$mae >= stats$target_mae[i])) / 201) < 1e-12)
}
manifest <- list()
manifest$status <- "PASS"
manifest$pdf <- file.path("reproduced", pdf_name)
manifest$random_controls_per_tissue <- 200L
write_json(manifest, file.path(result_dir, "validation.json"), pretty = TRUE, auto_unbox = TRUE)
cat("Wrote", file.path(output_dir, pdf_name), "\n")
