# Apply to each Mutect2 allele using forward and reverse counts.
strand_pass <- function(vaf, ref_fwd, ref_rev, alt_fwd, alt_rev) {
    if (vaf >= 0.5) return(TRUE)
    counts <- rbind(c(ref_fwd, ref_rev), c(alt_fwd, alt_rev))
    if (anyNA(counts) || any(rowSums(counts) == 0) || any(colSums(counts) == 0))
        return(FALSE)

    ci <- tryCatch(fisher.test(counts, conf.level = 0.95)$conf.int,
                   error = function(e) c(NA, NA))
    isTRUE(ci[2] >= 1 / sqrt(2) && ci[1] <= sqrt(2))
}
