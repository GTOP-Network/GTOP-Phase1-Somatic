suppressPackageStartupMessages({library(fgsea); library(data.table)})
uni <- fread("/media/dubai/home/limingshi/bioage_vs_age_rnaseqc_20261110/results/pathway_universe.csv")
pathways <- lapply(split(uni$gene_symbol, uni$gs_name), unique)
clean_rank <- function(dt, col) {
  v <- as.numeric(dt[[col]]); ok <- is.finite(v) & !is.na(dt$gene_symbol)
  sym <- as.character(dt$gene_symbol[ok]); val <- v[ok]
  o <- order(-abs(val)); sym <- sym[o]; val <- val[o]
  d <- duplicated(sym); sym <- sym[!d]; val <- val[!d]
  stats <- val; names(stats) <- sym; sort(stats, decreasing=TRUE)
}
tis <- c("Adrenal_Gland","Gallbladder","Heart","Liver","Lung","Muscle","Pancreas","Skin","Whole_Blood")
res <- list()
for (t in tis) {
  dt <- fread(paste0("corr_", t, ".csv"))
  for (md in c("gap_noBatch","gap_noBatch_sex")) {
    if (!md %in% names(dt)) next
    st <- clean_rank(as.data.frame(dt), md)
    if (!length(st) || sum(is.finite(st)) < 100) { cat(t, md, "SKIP\n"); next }
    set.seed(20261113)
    r <- suppressWarnings(as.data.frame(fgsea(pathways=pathways, stats=st,
                              minSize=1, maxSize=Inf, nPermSimple=10000, eps=0)))
    r$leadingEdge <- vapply(r$leadingEdge, paste, collapse=";", character(1))
    r$context <- t; r$analysis <- md; r$n_genes_ranked <- length(st)
    res[[paste(t,md)]] <- r
    cat(sprintf("%-14s %-16s tested=%5d sig=%5d\n", t, md, nrow(r), sum(r$padj<0.05, na.rm=TRUE)))
  }
}
g <- rbindlist(res, fill=TRUE)
fwrite(g, "gsea_newgap.csv")
cat("\n=== 152 分母覆盖 ===\n")
a <- fread("/media/london_A/limingshi/somatic/Aging_analysis/_archive_20261202/RNA_age_gap_validation_20261024/results/nature_concordance_all/nature_human_aging_significant_classified.csv")
sz <- uni[, .N, by=gs_name]; R152 <- a$gs_name[a$gs_name %in% sz$gs_name]
for (md in unique(g$analysis)) {
  s <- g[analysis==md & padj<0.05]
  rec <- s[pathway %in% R152, .(n=uniqueN(context)), by=pathway]
  cat(sprintf("%-16s 组合=%5d 去重=%4d | %3d/152 | 2+:%3d 3+:%3d 4+:%3d 5+:%3d 6+:%3d 7+:%3d 8+:%3d 9:%d\n",
      md, nrow(s), uniqueN(s$pathway), nrow(rec), sum(rec$n>=2), sum(rec$n>=3),
      sum(rec$n>=4), sum(rec$n>=5), sum(rec$n>=6), sum(rec$n>=7), sum(rec$n>=8), sum(rec$n>=9)))
}
