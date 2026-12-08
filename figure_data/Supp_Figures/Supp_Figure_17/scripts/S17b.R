suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
package <- dirname(dirname(normalizePath(script)))
d <- fread(file.path(package, "input", "S17b", "perturbation_results.csv"))
full <- d[state == "Full", age_gap_years]
target <- d[state == "SBS22a/b deletion", change_in_age_gap_years]
random <- d[state == "Matched random deletion", change_in_age_gap_years]
stopifnot(length(full) == 1L, length(target) == 1L, length(random) == 1000L,
          all(d[state != "Full", total_removed] == 943L),
          max(abs(d$age_gap_years - full - d$change_in_age_gap_years)) < 1e-10)
middle <- median(random)
n_below <- sum(random <= target)
p <- (1 + n_below) / (1 + length(random))

states <- c("Matched random removal", "SBS22a/b removal")
palette <- setNames(c("#2B6788", "#C85086"), states)
markers <- data.table(state = factor(states, levels = rev(states)),
                      delta = c(middle, target))
markers[, label := sprintf("%+.2f y", delta)]
markers[state == "Matched random removal", `:=`(text_x = delta - .24, text_hjust = 1)]
markers[state == "SBS22a/b removal", `:=`(text_x = delta + .24, text_hjust = 0)]
counts <- hist(random, breaks = seq(floor(min(random)), ceiling(max(random)), by = 1), plot = FALSE)
ydraw <- max(counts$counts)
distribution <- ggplot(data.table(delta = random), aes(delta)) +
  geom_histogram(binwidth = 1, boundary = 0, fill = "#D5E4EC", colour = "white", linewidth = .25) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = .34, colour = "grey55") +
  geom_vline(data = markers, aes(xintercept = delta, colour = state), linewidth = .85,
             key_glyph = draw_key_path) +
  geom_text(data = markers, aes(text_x, ydraw * 1.075, label = label, colour = state,
                               hjust = text_hjust),
            vjust = 0, size = 2.9, show.legend = FALSE) +
  scale_colour_manual(values = palette[states], name = NULL) +
  expand_limits(y = ydraw * 1.22) +
  labs(subtitle = sprintf("P = %.3f", p),
       x = "Change in age gap (years)", y = "Random removals") +
  theme_classic(base_size = 10) +
  theme(plot.subtitle = element_text(colour = "black", size = 9.2, hjust = 0,
                                    margin = margin(b = 2)),
        axis.title = element_text(size = 8.6, colour = "black"),
        axis.text = element_text(size = 8.6, colour = "black"),
        legend.position = "bottom",
        legend.text = element_text(size = 7.2),
        legend.key.width = grid::unit(11, "pt"),
        legend.spacing.x = grid::unit(3, "pt"),
        legend.margin = margin(2, 0, 0, 0))

out <- file.path(package, "reproduced")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
grDevices::pdf(file.path(out, "S17b.pdf"), width = 3.2, height = 2.23, useDingbats = FALSE)
print(distribution)
dev.off()
