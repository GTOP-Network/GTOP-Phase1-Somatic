# The vertical layout uses the same age-group scores as Fig. 4c.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
figure_dir <- dirname(dirname(normalizePath(script)))
source(file.path(figure_dir, "scripts", "draw_Fig4c.R"))
