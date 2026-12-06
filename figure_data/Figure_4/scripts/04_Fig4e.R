# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(code_file));KEY<-'04_Fig4e'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-PACKAGE;result_dir<-file.path(PACKAGE,'validation_results')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
suppressPackageStartupMessages({library(data.table); library(ggplot2);library(grid);library(gtable)})
pred_path <- file.path(input_dir, "oof_predictions.csv")

EXTREME_Z <- 1.5

zscore_safe <- function(x) {
  mu <- mean(x, na.rm = TRUE)
  sigma <- sd(x, na.rm = TRUE)
  if (is.na(sigma) || sigma == 0) {
    return(rep(0, length(x)))
  }
  (x - mu) / sigma
}

aging_label <- function(z) {
  fifelse(z > EXTREME_Z, "fast", fifelse(z < -EXTREME_Z, "slow", "neutral"))
}

# ---- Read scenario OOF predictions, compute LOWESS age gaps (analysis_age_gap.R) ----
gap_input <- fread(pred_path)
stopifnot(all(c("sample", "tissue", "true_age", "predicted_age_enet") %in%
                names(gap_input)))
gap_input[, `:=`(
  individual = sub("-[0-9]+$", "", sample),
  predicted_age = predicted_age_enet
)]

compute_lowess_gap <- function(dt) {
  fit <- lowess(x = dt$true_age, y = dt$predicted_age, f = 2 / 3)
  expected <- approx(
    x = fit$x,
    y = fit$y,
    xout = dt$true_age,
    rule = 2,
    ties = mean
  )$y
  gap <- dt$predicted_age - expected
  dt[, expected_biological_age := expected]
  dt[, age_gap := gap]
  dt[, age_gap_z := zscore_safe(gap)]
  dt
}

gap_all <- rbindlist(
  lapply(unique(gap_input$tissue), function(tissue_name) {
    tissue_dt <- copy(gap_input[tissue == tissue_name][order(true_age, sample_order)])
    compute_lowess_gap(tissue_dt)
  }),
  use.names = TRUE,
  fill = TRUE
)

# ---- Donor x tissue aggregation (analysis_age_gap.R lines 268-300) ----
donor_tissue <- gap_all[, .(
  n_samples_within_donor_tissue = .N,
  chronological_age = first(true_age),
  mean_predicted_age = mean(predicted_age),
  mean_expected_biological_age = mean(expected_biological_age),
  mean_age_gap = mean(age_gap),
  median_age_gap = median(age_gap),
  sample_ids = paste(sample, collapse = ";")
), by = .(individual, tissue)]
donor_tissue[, donor_tissue_gap_z := zscore_safe(mean_age_gap), by = tissue]
donor_tissue[, aging_speed := aging_label(donor_tissue_gap_z)]
donor_tissue[, is_extreme_donor_tissue := as.integer(abs(donor_tissue_gap_z) > EXTREME_Z)]

# ---- Donor burden table (analysis_age_gap_heterogeneity.R lines 193-217) ----
burden_dt <- donor_tissue[, .(
  chronological_age = first(chronological_age),
  n_tissues_observed = .N,
  fast_tissue_count = sum(donor_tissue_gap_z > EXTREME_Z, na.rm = TRUE),
  slow_tissue_count = sum(donor_tissue_gap_z < -EXTREME_Z, na.rm = TRUE),
  burden_mean_z = mean(donor_tissue_gap_z, na.rm = TRUE),
  burden_abs_mean_z = mean(abs(donor_tissue_gap_z), na.rm = TRUE),
  burden_positive_sum = sum(pmax(donor_tissue_gap_z, 0), na.rm = TRUE),
  burden_positive_mean = mean(pmax(donor_tissue_gap_z, 0), na.rm = TRUE),
  burden_negative_sum = sum(pmin(donor_tissue_gap_z, 0), na.rm = TRUE),
  heterogeneity_sd = if (.N > 1) sd(donor_tissue_gap_z, na.rm = TRUE) else 0,
  heterogeneity_range = max(donor_tissue_gap_z, na.rm = TRUE) - min(donor_tissue_gap_z, na.rm = TRUE),
  top_fast_tissues = paste(tissue[order(-donor_tissue_gap_z)][seq_len(min(3, .N))], collapse = ";"),
  top_slow_tissues = paste(tissue[order(donor_tissue_gap_z)][seq_len(min(3, .N))], collapse = ";")
), by = individual]
burden_dt[, burden_score := burden_positive_sum]
burden_dt[, burden_score_normalized := burden_positive_mean]

# ---- Tissue order by clustered tissue-tissue gap correlation (lines 219-253) ----
tissue_label_map <- c(
  "Heart" = "Heart",
  "Skin" = "Skin",
  "Gallbladder" = "Gallbladder",
  "Liver" = "Liver",
  "Adrenal_Gland" = "Adrenal gland",
  "Muscle" = "Muscle",
  "Pancreas" = "Pancreas",
  "Whole_Blood" = "Whole blood",
  "Lung" = "Lung"
)

gap_wide <- dcast(donor_tissue, individual ~ tissue, value.var = "donor_tissue_gap_z")
gap_mat <- as.matrix(gap_wide[, -1])
rownames(gap_mat) <- gap_wide$individual

cor_mat <- matrix(NA_real_, ncol = ncol(gap_mat), nrow = ncol(gap_mat),
                  dimnames = list(colnames(gap_mat), colnames(gap_mat)))
p_mat <- cor_mat
n_mat <- cor_mat
for (i in seq_len(ncol(gap_mat))) {
  for (j in seq_len(ncol(gap_mat))) {
    keep <- complete.cases(gap_mat[, i], gap_mat[, j])
    n_pair <- sum(keep)
    n_mat[i, j] <- n_pair
    if (n_pair >= 3) {
      tst <- suppressWarnings(cor.test(gap_mat[keep, i], gap_mat[keep, j],
                                       method = "spearman"))
      cor_mat[i, j] <- unname(tst$estimate)
      p_mat[i, j] <- tst$p.value
    }
  }
}

cor_for_order <- cor_mat
cor_for_order[is.na(cor_for_order)] <- 0
diag(cor_for_order) <- 1
col_order <- c("Skin", "Adrenal_Gland", "Heart", "Lung", "Pancreas", "Liver", "Muscle", "Gallbladder", "Whole_Blood")

# Clinical statuses are packaged by donor ID; no external workbook is required.
clinical <- fread(file.path(input_dir, "donor_clinical_annotations.csv"))
required_clinical <- c("individual", "sex", "smoking", "alcohol")
if (!all(required_clinical %in% names(clinical)) ||
    anyNA(clinical[, ..required_clinical]) || anyDuplicated(clinical$individual)) {
  stop("Invalid packaged donor clinical annotations")
}
if (!all(clinical$sex %in% c("Male", "Female")) ||
    !all(clinical$smoking %in% c("Yes", "No")) ||
    !all(clinical$alcohol %in% c("Yes", "No"))) {
  stop("Unexpected clinical annotation categories")
}
fwrite(donor_tissue, file.path(result_dir, "donor_tissue_age_gaps_recomputed.csv"))
fwrite(burden_dt, file.path(result_dir, "heterogeneity_burden_scores_recomputed.csv"))

# ---- Heatmap data (lines 255-339) ----
heatmap_dt <- melt(gap_wide, id.vars = "individual", variable.name = "tissue", value.name = "gap_z")
heatmap_dt <- merge(heatmap_dt, burden_dt[, .(individual, burden_score, burden_score_normalized, fast_tissue_count, slow_tissue_count)], by = "individual", all.x = TRUE)
# Sort donors by age, breaking ties by donor ID.
burden_dt[, smoking_order := clinical$smoking[match(individual, clinical$individual)]]
if (anyNA(burden_dt$smoking_order)) stop("Some heatmap donors lack clinical records")
burden_dt[,donor_order:=gap_input$donor_order[match(individual,gap_input$individual)]]
row_order <- burden_dt[order(chronological_age, donor_order), individual]
heatmap_dt[, individual := factor(individual, levels = row_order)]
heatmap_dt[, tissue := factor(tissue, levels = col_order)]
heatmap_donor_levels <- row_order
axis_age <- data.table(individual=heatmap_donor_levels, x=seq_along(heatmap_donor_levels))
axis_age[,age:=burden_dt$chronological_age[match(individual,burden_dt$individual)]]
stopifnot(!anyNA(axis_age$age),all(diff(axis_age$age)>=0))
axis_age[,decade:=10L*floor(age/10)]
age_ticks <- axis_age[,.(x=mean(x),n_donors=.N),by=decade][order(decade)]
age_ticks[,label:=sprintf('%d-%d',decade,decade+9L)]
fwrite(age_ticks,file.path(result_dir,'donor_age_interval_ticks.csv'))
fwrite(data.table(donor_number=seq_along(heatmap_donor_levels),individual=heatmap_donor_levels),file.path(result_dir,"heatmap_donor_number_mapping.csv"))
heatmap_dt[, x_plot := as.integer(individual)]
heatmap_tissue_y_spacing <- 1
heatmap_tissue_tile_height <- 1
heatmap_dt[, y_plot := match(as.character(tissue), col_order) * heatmap_tissue_y_spacing]

heatmap_metric_dt <- burden_dt[, .(
  individual,
  mean_z = burden_mean_z,
  sd_z = heterogeneity_sd,
  donor_age = chronological_age
)]
heatmap_metric_dt[, individual := factor(individual, levels = heatmap_donor_levels)]
heatmap_metric_dt[, x_plot := as.integer(individual)]
age_palette <- c("#AEECEF", "#B9E6FF", "#53599A")
age_mid <- 45
age_bounds <- range(heatmap_metric_dt$donor_age, na.rm = TRUE)
age_mid_clamped <- max(age_bounds[[1]], min(age_bounds[[2]], age_mid))
# Anchor the middle colour at age 45; the same mapping feeds the tiles and the legend.
age_anchor_vals <- scales::rescale(
  c(age_bounds[[1]], age_mid_clamped, age_bounds[[2]]), from = age_bounds)
age_pal_fn <- scales::gradient_n_pal(age_palette, values = age_anchor_vals)
# scales >= 1.4 expects palette input already rescaled to [0, 1].
heatmap_metric_dt[, age_color := age_pal_fn(scales::rescale(donor_age, from = age_bounds))]

# Unadjusted SD of RMSE-scaled age gaps across tissues (same S4a base outcome).
a <- fread(file.path(input_dir,'donor_SD_RMSE.csv'))
heatmap_metric_dt[,sd_value:=a$sd_gap_rmse[match(as.character(individual),a$donor)]]
fwrite(heatmap_metric_dt[,.(individual,sd_value)],file.path(result_dir,'heatmap_sd_annotations.csv'))

heatmap_n_tissues <- length(col_order)
heatmap_tissue_top <- heatmap_n_tissues * heatmap_tissue_y_spacing
heatmap_mean_baseline <- heatmap_tissue_top + 2.15
heatmap_metric_half_height <- 1.35
heatmap_sd_bottom <- heatmap_mean_baseline + heatmap_metric_half_height + 0.55
heatmap_sd_top <- heatmap_sd_bottom + 1.45
# SD sits directly below donor age; single-tissue donors are grey (undefined SD).
heatmap_annotation_base <- heatmap_mean_baseline + heatmap_metric_half_height + 0.72
heatmap_sex_y <- heatmap_annotation_base
heatmap_alcohol_y <- heatmap_annotation_base + 1
heatmap_smoking_y <- heatmap_annotation_base + 2
heatmap_adj_y <- heatmap_annotation_base + 3
heatmap_age_y <- heatmap_annotation_base + 4
heatmap_bar_width <- 0.88

# Clinical exposure rows sit above the existing age strip, in heatmap order.
clinical_index <- match(heatmap_donor_levels, clinical$individual)
if (anyNA(clinical_index)) stop("Some heatmap donors lack clinical records")
exposure_dt <- data.table(
  donor_number = seq_along(heatmap_donor_levels),
  x_plot = seq_along(heatmap_donor_levels),
  sex = clinical$sex[clinical_index],
  smoking = clinical$smoking[clinical_index],
  alcohol = clinical$alcohol[clinical_index]
)
if (any(exposure_dt$sex == "Unknown")) stop("Unknown sex among heatmap donors")
fwrite(exposure_dt[, .(donor_number, sex, smoking, alcohol)],
       file.path(result_dir, "heatmap_clinical_annotations.csv"))
fwrite(exposure_dt[, .(donor_number, smoking, alcohol)],
       file.path(result_dir, "heatmap_smoking_alcohol_annotations.csv"))
sex_colours <- c(Male = "#3D405B", Female = "#F2CC8F", Unknown = "#B8B8B8")
sex_tiles <- exposure_dt[, .(x_plot, y_plot = heatmap_sex_y, sex)]
sex_tiles[, fill_colour := unname(sex_colours[sex])]
exposure_colours <- c(Yes = "#E07A5F", No = "#F4F1DE", Unknown = "#B8B8B8")
exposure_tiles <- rbindlist(list(
  exposure_dt[, .(x_plot, y_plot = heatmap_smoking_y, status = smoking)],
  exposure_dt[, .(x_plot, y_plot = heatmap_alcohol_y, status = alcohol)]
))
exposure_tiles[, fill_colour := unname(exposure_colours[status])]

# Use the same RMSE normalization for the donor mean as for heatmap cells.
mean_gap_source <- fread(file.path(input_dir,'donor_tissue_gap_RMSE.csv'))
mean_normalized <- mean_gap_source[,.(mean_normalized_age_gap=mean(gap_rmse_units),n_tissues=.N),by=donor]
heatmap_metric_dt[,mean_z:=mean_normalized$mean_normalized_age_gap[match(as.character(individual),mean_normalized$donor)]]
stopifnot(all(is.finite(heatmap_metric_dt$mean_z)))
fwrite(mean_normalized,file.path(result_dir,'mean_normalized_age_gap_annotations.csv'))
heatmap_mean_scale <- max(abs(heatmap_metric_dt$mean_z), na.rm = TRUE)
if (!is.finite(heatmap_mean_scale) || heatmap_mean_scale == 0) {
  heatmap_mean_scale <- 1
}
heatmap_sd_scale <- max(heatmap_metric_dt$sd_z, na.rm = TRUE)
if (!is.finite(heatmap_sd_scale) || heatmap_sd_scale == 0) {
  heatmap_sd_scale <- 1
}

heatmap_mean_bar_dt <- copy(heatmap_metric_dt)
heatmap_mean_bar_dt[, y_end := heatmap_mean_baseline + (mean_z / heatmap_mean_scale) * heatmap_metric_half_height]
heatmap_mean_bar_dt[, `:=`(
  xmin = x_plot - heatmap_bar_width / 2,
  xmax = x_plot + heatmap_bar_width / 2,
  ymin = pmin(heatmap_mean_baseline, y_end),
  ymax = pmax(heatmap_mean_baseline, y_end)
)]

# Yellow sequential heatmap of unadjusted SD; undefined single-tissue SD is grey.
# SD row uses the requested affine min-max normalization; missing SD stays NA.
heatmap_metric_dt[,sd_raw:=sd_value]
sd_raw_bounds <- range(heatmap_metric_dt$sd_raw,na.rm=TRUE)
heatmap_metric_dt[,sd_value:=2*(sd_raw-sd_raw_bounds[1])/diff(sd_raw_bounds)-1]
fwrite(heatmap_metric_dt[,.(individual,sd_raw,sd_normalized=sd_value)],file.path(result_dir,'SD_normalization_source.csv'))
fwrite(data.table(raw_min=sd_raw_bounds[1],raw_max=sd_raw_bounds[2],normalized_min=-1,normalized_max=1),file.path(result_dir,'SD_normalization_parameters.csv'))
adj_bounds <- range(heatmap_metric_dt$sd_value,na.rm=TRUE)
adj_palette <- c("#2166AC","#FFFFFF","#B2182B")
adj_scale <- grDevices::colorRampPalette(adj_palette)(256)
heatmap_metric_dt[,adj_color:="#D9D9D9"]
heatmap_metric_dt[is.finite(sd_value),adj_color:=adj_scale[1L+round(255*(sd_value-adj_bounds[1])/diff(adj_bounds))]]
fwrite(heatmap_metric_dt[,.(individual,sd_value,fill_color=adj_color)],file.path(result_dir,'heatmap_sd_tile_data.csv'))

# Heatmap cells and the donor mean annotation both use gap/tissue RMSE.
scaled_gaps <- fread(file.path(input_dir,'donor_tissue_gap_RMSE.csv'))
heatmap_dt[,gap_z:=scaled_gaps$gap_rmse_units[match(paste(as.character(individual),as.character(tissue)),paste(scaled_gaps$donor,scaled_gaps$tissue))]]
heatmap_extreme_dt <- heatmap_dt[!is.na(gap_z) & (gap_z > EXTREME_Z | gap_z < -EXTREME_Z)]
heatmap_extreme_dt[, tissue_state := fifelse(gap_z > EXTREME_Z, "Fast tissue", "Slow tissue")]
heatmap_y_breaks <- c(seq_along(col_order) * heatmap_tissue_y_spacing,
                      heatmap_mean_baseline,
                      heatmap_sex_y, heatmap_alcohol_y, heatmap_smoking_y, heatmap_adj_y,
                      heatmap_age_y)
heatmap_y_labels <- c(
  unname(tissue_label_map[col_order]),
  "Mean gap",
  "Sex",
  "Alcohol",
  "Smoking",
  "SD",
  "Donor age (y)"
)
# ---- Heatmap plot (lines 527-646, verbatim) ----
plot_theme <- theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    strip.background = element_rect(fill = "grey95")
  )

heatmap_dt[,donor_order:=gap_input$donor_order[match(as.character(individual),gap_input$individual)]]
setorder(heatmap_dt,donor_order)
p_heatmap <- ggplot() +
  geom_tile(data=heatmap_metric_dt,aes(x=x_plot,y=heatmap_adj_y),
            width=1,height=1,fill=heatmap_metric_dt$adj_color,
            colour="white",linewidth=.15) +
  geom_hline(yintercept = heatmap_mean_baseline, color = "grey45", linewidth = 0.22) +
  geom_rect(
    data = heatmap_mean_bar_dt[mean_z >= 0],
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "#9B2915",
    color = NA
  ) +
  geom_rect(
    data = heatmap_mean_bar_dt[mean_z < 0],
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "#50A2A7",
    color = NA
  ) +
  geom_tile(
    data = heatmap_metric_dt,
    aes(x = x_plot, y = heatmap_age_y),
    inherit.aes = FALSE, width = 1, height = 1,
    fill = heatmap_metric_dt$age_color, color = "white", linewidth = 0.15
  ) +
  geom_tile(
    data = exposure_tiles,
    aes(x = x_plot, y = y_plot),
    inherit.aes = FALSE, width = 1, height = 1,
    fill = exposure_tiles$fill_colour, color = "white", linewidth = 0.15
  ) +
  geom_tile(
    data = sex_tiles,
    aes(x = x_plot, y = y_plot),
    inherit.aes = FALSE, width = 1, height = 1,
    fill = sex_tiles$fill_colour, color = "white", linewidth = 0.15
  ) +
  geom_tile(
    data = heatmap_dt,
    aes(x = x_plot, y = y_plot, fill = gap_z),
    color = NA,
    width = 1,
    height = heatmap_tissue_tile_height
  ) +
  scale_fill_gradient2(
    low = "#50A2A7", mid = "#FFFFFF", high = "#9B2915",
    midpoint = 0, na.value = "grey93",
    guide = guide_colorbar(direction = "horizontal", title.position = "top", barwidth = 4, barheight = 0.45)
  ) +
  scale_x_continuous(
    breaks = seq_along(heatmap_donor_levels),
    labels = as.character(seq_along(heatmap_donor_levels)),
    limits = c(0.5, length(heatmap_donor_levels) + 0.5),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = heatmap_y_breaks,
    labels = heatmap_y_labels,
    expand = expansion(add = c(0.25, 0.18))
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Normalized age gap"
  ) +
  coord_fixed(ratio = 1, clip = "off") +
  plot_theme +
  theme(
    axis.text.x = element_text(size = 7, angle = 0, hjust = 0.5, vjust = 1, color = "black"),
    axis.text.y = element_text(size = 9.2, color = "black"),
    legend.title = element_text(face = "plain", size = 9, color = "black"),
    legend.text = element_text(face = "plain", size = 8.5, color = "black"),
    plot.margin = margin(t = 4, r = 6, b = 2, l = 4)
  )

# Extend the canvas for the three clinical rows without drawing over the heatmap.
heatmap_height <- 382/72
age_key_plot <- ggplot(data.frame(age = age_bounds), aes(x = age, y = age, fill = age)) +
  geom_tile() +
  scale_fill_gradientn(
    name = "Donor age (y)", colours = age_palette, values = age_anchor_vals,
    limits = age_bounds, breaks = c(20, 45, 70),
    guide = guide_colorbar(direction = "horizontal", title.position = "top", barwidth = 5.5, barheight = 0.45)
  ) +
  theme_void() +
  theme(legend.position = "right",
        legend.title = element_text(size = 9, face = "plain"),
        legend.text = element_text(size = 8.5))
sex_key_plot <- ggplot(
  data.frame(sex = factor(c("Male", "Female"), levels = c("Male", "Female"))),
  aes(x = sex, y = 1, fill = sex)
) +
  geom_tile() +
  scale_fill_manual(name = "Sex", values = sex_colours[c("Male", "Female")],
                    drop = FALSE) +
  theme_void() +
  theme(legend.position = "right",
        legend.title = element_text(size = 9, face = "plain"),
        legend.text = element_text(size = 8.5))
exposure_key_plot <- ggplot(
  data.frame(status = factor(c("Yes", "No"), levels = c("Yes", "No"))),
  aes(x = status, y = 1, fill = status)
) +
  geom_tile() +
  scale_fill_manual(name = "Smoking / alcohol",
                    values = exposure_colours[c("Yes", "No")], drop = FALSE) +
  theme_void() +
  theme(legend.position = "right",
        legend.title = element_text(size = 9, face = "plain"),
        legend.text = element_text(size = 8.5))
gap_key_plot <- ggplot(
  data.frame(x = 1, gap_z = range(heatmap_dt$gap_z, na.rm = TRUE)),
  aes(x = x, y = gap_z, fill = gap_z)
) +
  geom_tile() +
  scale_fill_gradient2(
    name = "Normalized age gap", low = "#50A2A7", mid = "#FFFFFF", high = "#9B2915",
    midpoint = 0, breaks = scales::breaks_pretty(n=5),
    guide = guide_colorbar(direction = "horizontal", title.position = "top", barwidth = 5.5, barheight = 0.45)
  ) +
  theme_void() +
  theme(legend.position = "right",
        legend.title = element_text(size = 9, face = "plain"),
        legend.text = element_text(size = 8.5))
sd_key_plot <- ggplot(data.frame(x=1,sd=c(-1,1)),aes(x,sd,fill=sd))+
 geom_tile()+scale_fill_gradient2(name='Normalized SD',low='#2166AC',mid='white',high='#B2182B',midpoint=0,limits=c(-1,1),breaks=c(-1,0,1),guide=guide_colorbar(direction='horizontal',title.position='top',barwidth=5.5,barheight=.45))+
 theme_void()+theme(legend.position='right',legend.title=element_text(size=9,face='plain'),legend.text=element_text(size=8.5))
# Each guide is drawn vertically, arranged in a 3 x 2 grid to the right of the heatmap.
legend_bottom_theme <- theme(
  legend.position = "bottom", legend.direction = "vertical",
  legend.box = "horizontal", legend.title.position = "top",
  legend.title = element_text(hjust = 0, size = 9),
  # No vertical margins: the stacked column must run edge-to-edge with the
  # heatmap panel. Horizontal margins keep the guides off the column border.
  legend.margin = margin(0, 2, 0, 2),
  legend.key.width = grid::unit(10, "pt"),
  legend.key.height = grid::unit(10, "pt")
)
bottom_legend <- function(p, discrete = FALSE) {
  p <- p + legend_bottom_theme
  if (discrete) p <- p + guides(
    fill = guide_legend(nrow = 1, title.position = "top"),
    shape = guide_legend(nrow = 1, title.position = "top"),
    colour = guide_legend(nrow = 1, title.position = "top")
  )
  g <- cowplot::get_legend(p)
  # get_legend() pads the gtable with flexible (null) units that centre each
  # legend in its cell. Zero them so the legend has a fixed size and can be
  # packed tightly, flush left, with its neighbours.
  for (i in seq_along(g$widths)) {
    if (grid::unitType(g$widths[i]) == "null") g$widths[i] <- grid::unit(0, "pt")
  }
  for (i in seq_along(g$heights)) {
    if (grid::unitType(g$heights[i]) == "null") g$heights[i] <- grid::unit(0, "pt")
  }
  g
}
# Stack the legends into one compact column. Each legend is anchored to the
# left edge of its row via its own viewport: rbind(size = "max") widens every
# row to the widest legend and would otherwise centre the narrower ones.
legend_grobs <- list(
  bottom_legend(age_key_plot), bottom_legend(sex_key_plot, TRUE),
  bottom_legend(exposure_key_plot, TRUE), bottom_legend(gap_key_plot), bottom_legend(sd_key_plot)
)
legend_left_grob <- function(g) {
  grid::grobTree(g, vp = grid::viewport(
    x = grid::unit(0, "npc"), y = grid::unit(1, "npc"),
    width = sum(g$widths), height = sum(g$heights),
    just = c("left", "top")
  ))
}
legend_heights <- lapply(legend_grobs, function(g) sum(g$heights))
n_legends <- length(legend_grobs)
# Alternate fixed legend rows with flexible spacers so the legend column spans
# exactly the same height as the heatmap panel, with even gaps between legends.
legend_row_heights <- list()
legend_rows <- integer(n_legends)
for (i in seq_len(n_legends)) {
  legend_row_heights <- c(legend_row_heights, list(legend_heights[[i]]))
  legend_rows[i] <- length(legend_row_heights)
  if (i < n_legends) legend_row_heights <- c(legend_row_heights, list(grid::unit(1, "null")))
}
legend_grid <- gtable::gtable(
  widths = grid::unit(1, "null"),
  heights = do.call(grid::unit.c, legend_row_heights)
)
for (i in seq_len(n_legends)) {
  legend_grid <- gtable::gtable_add_grob(
    legend_grid, legend_left_grob(legend_grobs[[i]]), legend_rows[i], 1, clip = "off"
  )
}
# Insert the legend column into the heatmap gtable so it spans exactly the
# heatmap panel height rather than the whole canvas.
legend_col_width <- max(vapply(legend_grobs, function(g) {
  grid::convertWidth(sum(g$widths), "pt", valueOnly = TRUE)
}, numeric(1))) + 8
heat_grob <- ggplot2::ggplotGrob(p_heatmap + theme(legend.position = "none"))
panel_idx <- which(heat_grob$layout$name == "panel")
panel_t <- min(heat_grob$layout$t[panel_idx])
panel_b <- max(heat_grob$layout$b[panel_idx])
panel_r <- max(heat_grob$layout$r[panel_idx])
# Spacer column between the heatmap and the legends pushes the legend column right.
legend_gap <- 18
heat_grob <- gtable::gtable_add_cols(heat_grob, grid::unit(legend_gap, "pt"),
                                     pos = panel_r)
heat_grob <- gtable::gtable_add_cols(heat_grob, grid::unit(legend_col_width, "pt"),
                                     pos = panel_r + 1)
heat_grob <- gtable::gtable_add_grob(
  heat_grob, legend_grid, panel_t, panel_r + 2, panel_b, panel_r + 2, clip = "off"
)

lower <- heat_grob
built<-ggplot_build(p_heatmap)
xspan<-diff(built$layout$panel_params[[1]]$x.range)
yspan<-diff(built$layout$panel_params[[1]]$y.range)
panelrow<-lower$layout$t[lower$layout$name=='panel'][1]
panelcol<-lower$layout$l[lower$layout$name=='panel'][1]
plot_width_in<-12
cell_in<-plot_width_in/xspan
lower$widths[panelcol]<-unit(plot_width_in,'in')
lower$heights[panelrow]<-unit(cell_in*yspan,'in')
lower$respect<-FALSE
pdf(file.path(out_dir,'04_Fig4e.pdf'),width=15,height=4.35,useDingbats=FALSE)
grid.newpage();grid.draw(lower);dev.off()
