#!/usr/bin/env Rscript
# Input: hg38 BED6; SNV start=pos-1, end=pos, name=chrom:pos:ref:alt.
# motifbreakR 2.24.0.
library(BSgenome.Hsapiens.UCSC.hg38)
library(motifbreakR)
library(MotifDb)

# ---- 1. Variants and human JASPAR2022 motifs ----
variants_bed <- "/path/to/input/variants.bed"
snps <- snps.from.file(
    variants_bed, format = "bed",
    search.genome = BSgenome.Hsapiens.UCSC.hg38
)
motifs <- MotifDb[
    grepl("jaspar2022", values(MotifDb)$dataSource, ignore.case = TRUE) &
    values(MotifDb)$organism == "Hsapiens"
]

# ---- 2. Motif effects ----
hits <- motifbreakR(
    snpList = snps, filterp = TRUE, pwmList = motifs,
    threshold = 1e-4, bkg = c(A = .25, C = .25, G = .25, T = .25)
)
strong_hits <- hits[hits$effect == "strong" & hits$dataSource == "jaspar2022"]
