# The vertical layout uses the same age-group scores as Fig. 4c.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(dirname(normalizePath(script))), "Fig4c.R"))
