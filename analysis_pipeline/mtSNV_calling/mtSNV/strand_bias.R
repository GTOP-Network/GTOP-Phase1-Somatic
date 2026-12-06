# R's exact conditional odds-ratio CI, as used by the published Aging code.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2)
d <- read.delim(args[1], check.names=FALSE, stringsAsFactors=FALSE)
res <- data.frame(row_id=d$row_id, OR=NA_real_, CI_low=NA_real_, CI_high=NA_real_,
                  Fisher_p=NA_real_, Fisher_status=rep("MISSING_OR_DEGENERATE", nrow(d)),
                  Fisher_error=rep("", nrow(d)), stringsAsFactors=FALSE)

for (i in seq_len(nrow(d))) {
  v <- as.numeric(d[i,c("REF_FWD","REF_REV","ALT_FWD","ALT_REV")])
  if (all(is.finite(v)) && all(v >= 0) && all(v == floor(v))) {
    tab <- matrix(v, nrow=2)
    if (all(rowSums(tab) > 0) && all(colSums(tab) > 0)) {
      fit <- tryCatch(stats::fisher.test(tab, conf.level=0.95), error=function(e) {
        res$Fisher_error[i] <<- conditionMessage(e)
        NULL
      })
      if (!is.null(fit)) {
        res[i,c("OR","CI_low","CI_high","Fisher_p")] <-
          c(unname(fit$estimate), unname(fit$conf.int), fit$p.value)
        res$Fisher_status[i] <- "OK"
      } else res$Fisher_status[i] <- "FISHER_ERROR"
    }
  }
}
write.table(res, args[2], sep="\t", row.names=FALSE, quote=FALSE, na="NA")
