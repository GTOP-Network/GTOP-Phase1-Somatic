# Render the integrated tile layouts using the Fig. 4c implementation.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(dirname(normalizePath(script))), "Fig4c.R"))
