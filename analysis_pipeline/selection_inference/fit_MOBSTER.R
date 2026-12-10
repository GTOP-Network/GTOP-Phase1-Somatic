#!/usr/bin/env Rscript
# Input: one sample's mutation_key/VAF table; VAF >=0.01, >=20 rows and >=2 distinct VAFs.
# MOBSTER 1.0.0; configured peaks cutoff 0.02 and corrected Beta-b initialization.
library(mobster)

fit <- mobster::mobster_fit(
    x = mutations,
    description = "Sample VAF mixture",
    K = 1:3, samples = 5,
    init = "peaks", tail = c(TRUE, FALSE),
    epsilon = 1e-10, maxIter = 250,
    fit.type = "MM", seed = 12345,
    model.selection = "reICL",
    trace = FALSE, parallel = FALSE,
    pi_cutoff = 0.02, N_cutoff = 10
)
