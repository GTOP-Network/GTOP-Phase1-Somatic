#!/usr/bin/env Rscript
# motifbreakR 2.24.0.

suppressMessages({
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(motifbreakR)
  library(BiocParallel)
  library(MotifDb)
})
 
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("用法: Rscript motifbreakR_query.R <chrom> <pos> <ref> <alt> [threshold]\n",
       "  或: Rscript motifbreakR_query.R --batch variants.tsv [threshold]")
}
 
out_header <- c("geneSymbol", "dataSource", "effect", "alleleDiff", "pctRef", "pctAlt", "SNP_id")
 
emit_header_only <- function() {
  cat(paste(out_header, collapse = "\t"), "\n", sep = "")
  quit(status = 0)
}
 
# ── 解析参数：批量 or 单个 ──────────────────────────────────────
if (args[1] == "--batch") {
  if (length(args) < 2) stop("用法: Rscript motifbreakR_query.R --batch variants.tsv [threshold]")
  variants_file <- args[2]
  threshold <- if (length(args) >= 3) as.numeric(args[3]) else 1e-4
  variants <- read.table(variants_file, sep = "\t", stringsAsFactors = FALSE,
                          col.names = c("chrom", "pos", "ref", "alt"))
} else {
  if (length(args) < 4) stop("用法: Rscript motifbreakR_query.R <chrom> <pos> <ref> <alt> [threshold]")
  threshold <- if (length(args) >= 5) as.numeric(args[5]) else 1e-4
  variants <- data.frame(chrom = args[1], pos = as.integer(args[2]),
                          ref = args[3], alt = args[4], stringsAsFactors = FALSE)
}

threads = 20
 
if (any(is.na(variants$pos))) {
  stop("存在非法 pos（无法转换为整数）")
}
 
variants$snp_id <- sprintf("%s:%d:%s:%s", variants$chrom, variants$pos, variants$ref, variants$alt)
 
# 去重：既避免下游 duplicate row.names 报错，也省掉重复计算
dup <- duplicated(variants$snp_id)
if (any(dup)) {
  message(sprintf("警告: 输入中有 %d 个重复位点，已自动去重", sum(dup)))
  variants <- variants[!dup, , drop = FALSE]
}
 
# ── 一次性生成 bed，构造所有 SNP ────────────────────────────────
tmp_bed <- tempfile(pattern = "snp_", fileext = ".bed")
bed_lines <- sprintf("%s\t%d\t%d\t%s\t0\t+",
                      variants$chrom, variants$pos - 1L, variants$pos, variants$snp_id)
writeLines(bed_lines, tmp_bed)
 
snps.mb.frombed <- tryCatch(
  snps.from.file(
    file = tmp_bed,
    search.genome = BSgenome.Hsapiens.UCSC.hg38,
    format = "bed"
  ),
  error = function(e) {
    message(sprintf("snps.from.file 失败: %s", conditionMessage(e)))
    NULL
  }
)
unlink(tmp_bed)
 
if (is.null(snps.mb.frombed) || length(snps.mb.frombed) == 0) {
  emit_header_only()
}
 
# 保险：确保 GRanges names 唯一
if (any(duplicated(names(snps.mb.frombed)))) {
  names(snps.mb.frombed) <- make.unique(names(snps.mb.frombed))
}
 
# ── 关键加速点：只用 jaspar2022 子集的 pwmList ──────────────────
# MotifDb 里有上万条来自 jaspar2018 / hocomoco / uniprobe / cisbp 等各数据库的 motif，
# 而结果最终只保留 dataSource == "jaspar2022"，提前筛选可以让 motifbreakR
# 少扫描绝大多数用不到的 motif，是最大的性能瓶颈来源。
data(motifbreakR_motif)
pwmList <- MotifDb[
  grepl("jaspar2022", values(MotifDb)$dataSource, ignore.case = TRUE) &
  grepl("^Hsapiens$", values(MotifDb)$organism, ignore.case = TRUE)
]
 
if (length(pwmList) == 0) {
  message("警告: 未在 MotifDb 中找到 jaspar2022 子集，回退为全量 MotifDb（会明显更慢）")
  pwmList <- MotifDb
}
 
# ── 并行度：单个位点用 SerialParam 省起 worker 的开销；批量多个位点用多核 ──
bp <- if (nrow(variants) <= 1) {
  BiocParallel::SerialParam()
} else {
  BiocParallel::MulticoreParam(workers = min(threads, max(1, parallel::detectCores() - 1)))
}


 
results <- tryCatch(
  motifbreakR(
    snpList = snps.mb.frombed,
    filterp = TRUE,
    pwmList = pwmList,
    threshold = threshold,
    bkg = c(A = 0.25, C = 0.25, G = 0.25, T = 0.25),
    BPPARAM = bp
  ),
  error = function(e) {
    message(sprintf("motifbreakR 调用失败: %s", conditionMessage(e)))
    NULL
  }
)
 
if (is.null(results) || length(results) == 0) {
  emit_header_only()
}
 
# 修复 "duplicate row.names" 报错：一个 SNP 命中多个 motif 时，
# 结果 GRanges 里会有多条 range 用同一个 name，as.data.frame 会用 name 当 row.names 而报错。
if (any(duplicated(names(results)))) {
  names(results) <- make.unique(names(results))
}
 
df <- as.data.frame(results)
 
keep <- !is.na(df$effect) & df$effect == "strong" &
  !is.na(df$alleleDiff) & df$alleleDiff < 0 &
  !is.na(df$dataSource) & df$dataSource == "jaspar2022"
 
df <- df[keep, , drop = FALSE]
 
if (nrow(df) == 0) {
  emit_header_only()
}
 
# motifbreakR 结果通常自带 SNP_id 列（来自输入 GRanges 的 names）；
# 万一没有，就从 rownames 兜底还原（去掉 make.unique 加的 .1 .2 后缀）。
if (!"SNP_id" %in% colnames(df)) {
  df$SNP_id <- sub("\\.[0-9]+$", "", rownames(df))
}
 
present_cols <- out_header[out_header %in% colnames(df)]
missing_cols <- setdiff(out_header, present_cols)
for (col in missing_cols) {
  df[[col]] <- NA
}
df <- df[, out_header, drop = FALSE]
 
write.table(df, file = stdout(), sep = "\t", quote = FALSE, row.names = FALSE)
