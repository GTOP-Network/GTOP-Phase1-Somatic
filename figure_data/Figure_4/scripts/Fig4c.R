# The main Fig. 4c uses the same age-group scores and layout as the heatmap.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
figure_dir <- dirname(dirname(normalizePath(script)))
source(file.path(figure_dir, "scripts", "draw_Fig4c.R"))
