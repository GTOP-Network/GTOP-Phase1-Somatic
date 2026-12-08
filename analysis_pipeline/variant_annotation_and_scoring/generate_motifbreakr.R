#!/usr/bin/env Rscript
# motifbreakR 2.24.0; input: headerless chrom, pos, ref, alt TSV.
suppressPackageStartupMessages({
    library(BSgenome.Hsapiens.UCSC.hg38)
    library(motifbreakR)
    library(MotifDb)
    library(BiocParallel)
})

# ---- 1. Batch variants and human JASPAR2022 motifs ----
args <- commandArgs(TRUE)
variants <- read.table(args[1], sep = "\t", stringsAsFactors = FALSE,
    col.names = c("chrom", "pos", "ref", "alt"))
threshold <- as.numeric(args[2])
threads <- 20L
variants$SNP_id <- with(variants, paste(chrom, pos, ref, alt, sep = ":"))
variants <- variants[!duplicated(variants$SNP_id), ]
bed <- tempfile(fileext = ".bed")
write.table(with(variants, data.frame(chrom, pos - 1L, pos, SNP_id, 0, "+")),
    bed, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
snps <- snps.from.file(bed, search.genome = BSgenome.Hsapiens.UCSC.hg38,
    format = "bed")
unlink(bed)
motifs <- MotifDb[
    grepl("jaspar2022", values(MotifDb)$dataSource, ignore.case = TRUE) &
    grepl("^Hsapiens$", values(MotifDb)$organism, ignore.case = TRUE)]
stopifnot(length(motifs) > 0L)

# ---- 2. Predict motif effects ----
workers <- min(threads, max(1L, parallel::detectCores() - 1L))
backend <- if (nrow(variants) <= 1L) SerialParam() else MulticoreParam(workers)
hits <- motifbreakR(snpList = snps, filterp = TRUE, pwmList = motifs,
    threshold = threshold, bkg = c(A = .25, C = .25, G = .25, T = .25),
    BPPARAM = backend)

# ---- 3. Export strong JASPAR2022 effects for regulatory scoring ----
columns <- c("geneSymbol", "dataSource", "effect", "alleleDiff", "pctRef", "pctAlt", "SNP_id")
result <- as.data.frame(setNames(rep(list(character()), length(columns)), columns))
if (length(hits)) {
    names(hits) <- make.unique(names(hits))
    result <- as.data.frame(hits)
    if (!"SNP_id" %in% names(result)) {
        result$SNP_id <- sub("\\.[0-9]+$", "", rownames(result))
    }
    keep <- !is.na(result$effect) & result$effect == "strong" &
        !is.na(result$dataSource) & result$dataSource == "jaspar2022"
    result <- result[keep, columns, drop = FALSE]
}
write.table(result, stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
