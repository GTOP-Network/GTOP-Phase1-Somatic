suppressPackageStartupMessages(library(data.table))
# The major category of every pathway comes from the 152-row table built by
# build_major_category_152.py: Reactome and KEGG from their official hierarchies,
# Hallmark hand-curated. The previous table held only 147 pathways, the old
# left-panel universe, so the five pathway sets that Nature reports but that
# universe lacks had no category here and were silently dumped into "Other
# cellular processes" below. That fallback is gone: the table now covers the whole
# 152-pathway set, so a lookup miss is a genuine error and must fail loudly.
IN2  <- "/media/london_A/limingshi/somatic/Aging_analysis/BioAge_embedding_20261202/SuppFig21_noBatch_20261205/figure/input"
OUT  <- "."; dir.create(file.path(OUT,"final"), showWarnings=FALSE)
GSEA <- Sys.getenv("MK_GSEA_CSV", "gsea_newgap.csv")
uni  <- fread("/media/dubai/home/limingshi/bioage_vs_age_rnaseqc_20261110/results/pathway_universe.csv")
gs   <- split(uni$gene_symbol, uni$gs_name)
a    <- fread("/media/london_A/limingshi/somatic/Aging_analysis/_archive_20261202/RNA_age_gap_validation_20261024/results/nature_concordance_all/nature_human_aging_significant_classified.csv")
sz   <- uni[, .N, by=gs_name]; R152 <- a$gs_name[a$gs_name %in% sz$gs_name]
lp   <- fread(file.path(IN2,"left_panel_152_major_category.csv"))[, .(pathway, major_category)]
setkey(lp, pathway)
stopifnot(!anyDuplicated(lp$pathway), nrow(lp) == 152L, all(R152 %in% lp$pathway))
g    <- fread(GSEA)[analysis=="gap_noBatch"]

s <- g[padj<0.05 & pathway %in% R152]
n <- s[, .(n_tissues_significant=uniqueN(context),
           best_tissue=context[which.min(padj)], fdr=min(padj),
           nes=NES[which.min(padj)]), by=pathway]
n[, neglog10_fdr := -log10(fdr)][, direction := fifelse(nes>0,"up","down")]
n[, major_category := lp[pathway, major_category]]
# No fallback: the 152-row table covers every pathway the network can contain, so a
# missing category means the table and the significance set have drifted apart.
if (anyNA(n$major_category))
  stop("no major category for: ", paste(n$pathway[is.na(n$major_category)], collapse = "; "))
n[, module := major_category]
cat("节点:", nrow(n), "\n"); print(n[,.N,by=module][order(-N)])

cand <- n$pathway
e <- rbindlist(lapply(seq_along(cand), function(i) {
  if (i==length(cand)) return(NULL)
  data.table(from=cand[i], to=cand[(i+1):length(cand)],
    jaccard=sapply((i+1):length(cand), function(k)
      length(intersect(gs[[cand[i]]],gs[[cand[k]]]))/length(union(gs[[cand[i]]],gs[[cand[k]]]))))
}))
e <- e[jaccard >= 0.20]
e[, shared_genes := mapply(function(a,b) length(intersect(gs[[a]], gs[[b]])), from, to)]
e[, same_module := lp[from,major_category]==lp[to,major_category]]
e <- e[!is.na(same_module)]
fwrite(n, "final/nodes_nobatch.csv"); fwrite(e, "final/edges_nobatch.csv")
cat("\nnodes:", nrow(n), " edges:", nrow(e), "\n")
cat("n_tissues 分布:", paste(names(table(n$n_tissues_significant)), table(n$n_tissues_significant), sep=":", collapse=" "), "\n")
cat("≥k:", sapply(1:9, function(k) sum(n$n_tissues_significant>=k)), "\n")
