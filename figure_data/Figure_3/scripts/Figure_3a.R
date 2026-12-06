library(data.table)
library(ggplot2)
library(patchwork)

.script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
figure_dir <- dirname(dirname(normalizePath(.script_file)))

load(file.path(figure_dir, "input", "Figure_3a.RData"))

# The palette order controls the legend. The bars stack alphabetically.
signature_colors <- c(
  SBS1 = "#11A579", SBS4 = "#ceba97", SBS5 = "#2F8AC4", SBS6 = "#96CED5",
  SBS8 = "#FEE500", SBS18 = "#7F180D", SBS19 = "#7A5195", SBS22a = "#F97B72",
  SBS22b = "#ffbdce", SBS23 = "#8A9FD1", SBS40a = "#4eb3d3",
  SBS44 = "#A6BDD7", SBS92 = "#C17DA6", SBS96B = "#E68316"
)
sex_levels <- c("Female", "Male")

plot_data <- as.data.table(figure_3a_data)
sig_cols <- sort(setdiff(names(plot_data), c("Tissue", "Age", "Sex")))
tissues <- sort(unique(plot_data$Tissue))
tissues <- c(setdiff(tissues, "Heart"), intersect("Heart", tissues))
n_slots <- 10
tissue_start <- (seq_along(tissues) - 1) * (n_slots + 3)
midpoints <- tissue_start + n_slots / 2
x_limits <- c(0, max(tissue_start) + n_slots)
legend_breaks <- intersect(names(signature_colors), sig_cols)

panels <- vector("list", 2L * length(sex_levels))
for (sex_index in seq_along(sex_levels)) {
  sex <- sex_levels[[sex_index]]
  pieces <- vector("list", length(tissues))
  for (i in seq_along(tissues)) {
    # Rows within each tissue and sex are stored in their plot order.
    samples <- plot_data[Tissue == tissues[[i]] & Sex == sex]
    if (!nrow(samples)) next
    n <- nrow(samples)
    left <- tissue_start[[i]]
    width <- n_slots / n
    stacks <- melt(
      samples[, .SD, .SDcols = sig_cols][, x := seq_len(.N)],
      id.vars = "x", measure.vars = sig_cols,
      variable.name = "Signature", value.name = "Pct"
    )
    stacks[, ymax := cumsum(Pct), by = x]
    stacks[, `:=`(
      ymin = ymax - Pct, xmin = left + (x - 1) * width, xmax = left + x * width
    )]

    n_low <- sum(samples$Age < 45)
    n_high <- sum(samples$Age > 65)
    labels <- data.table(
      x = left + c(n_low / 2, n - n_high / 2) * width,
      y = 0.65, label = c("<45", ">65")
    )[c(n_low, n_high) > 0]
    pieces[[i]] <- list(
      rect = stacks[, .(xmin, xmax, ymin, ymax, Signature)],
      triangle = data.table(
        tissue = tissues[[i]], x = left + c(0, n_slots, n_slots), y = c(0, 0, 1)
      ),
      labels = labels
    )
  }
  rect <- rbindlist(c(list(data.table(
    xmin = numeric(), xmax = numeric(), ymin = numeric(), ymax = numeric(),
    Signature = factor(levels = sig_cols)
  )), lapply(pieces, `[[`, "rect")))
  triangles <- rbindlist(c(list(data.table(
    tissue = character(), x = numeric(), y = numeric()
  )), lapply(pieces, `[[`, "triangle")))
  labels <- rbindlist(c(list(data.table(
    x = numeric(), y = numeric(), label = character()
  )), lapply(pieces, `[[`, "labels")))

  main <- ggplot(rect) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                  fill = Signature), show.legend = TRUE) +
    scale_fill_manual(values = signature_colors, limits = sig_cols,
                      breaks = legend_breaks, name = "Signature") +
    scale_x_continuous(limits = x_limits, expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0), labels = scales::percent_format(scale = 1)) +
    labs(x = NULL, y = "Contribution (%)", title = sex) +
    theme_classic() +
    theme(axis.text.y = element_text(colour = "black"),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(), legend.key.size = grid::unit(0.4, "cm"),
          legend.text = element_text(size = 9),
          plot.title = element_text(size = 9, face = "bold", margin = margin(b = 2)),
          plot.margin = margin(5, 5, 0, 5))
  age <- ggplot() +
    geom_polygon(data = triangles, aes(x, y, group = tissue),
                 fill = "#90A4AE", colour = NA) +
    geom_text(data = labels, aes(x, y, label = label), size = 2.4, colour = "grey15") +
    scale_x_continuous(breaks = midpoints, limits = x_limits, expand = c(0, 0),
                       labels = if (sex == "Male") tissues else rep("", length(tissues))) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(axis.text.x = element_text(colour = "black", size = 9, margin = margin(t = 3)),
          plot.margin = margin(1, 5, 5, 5))
  panels[[2L * sex_index - 1L]] <- main
  panels[[2L * sex_index]] <- age
}

figure_3a <- wrap_plots(panels, ncol = 1,
                        heights = rep(c(2, 0.3), length(sex_levels)), guides = "collect") &
  theme(legend.position = "right")

# ---- output (added by figure_data packaging) ----
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
p_out <- figure_3a
pdf(file.path(figure_dir, "Figure_3a.pdf"), width = 12, height = 8)
print(p_out)
dev.off()
cat("[wrote] out/Figure_3a.pdf\n")
