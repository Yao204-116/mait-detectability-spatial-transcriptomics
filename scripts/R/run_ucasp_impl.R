# UCASpatial-style entropy-weighted NNLS on Visium V2 and HD32
source(file.path(Sys.getenv("MAIT_REPO_ROOT", "."), "scripts/R/ucasp_core.R"))
BASE <- "data/deconv"
OUT <- "data/results"
log <- function(...) cat(..., "\n", sep = "")

genes_all <- readLines(file.path(BASE, "genes.txt"))
keep_g <- !duplicated(genes_all); genes <- genes_all[keep_g]
ref <- as(readMM(file.path(BASE, "ref_counts.mtx"))[keep_g, ], "CsparseMatrix")
rmeta <- read.csv(file.path(BASE, "ref_meta.csv"), stringsAsFactors = FALSE)
dimnames(ref) <- list(genes, paste0(rmeta$rep, "_", rmeta$barcode))
rmeta$barcode <- colnames(ref)
model <- build_cgep(ref, rmeta)
saveRDS(model, file.path(OUT, "deconv_ucasp_model.rds"))

do_one <- function(tag, mf, metaf) {
  X <- as(readMM(file.path(BASE, mf))[keep_g, ], "CsparseMatrix")
  meta <- read.csv(file.path(BASE, metaf), stringsAsFactors = FALSE)
  dimnames(X) <- list(genes, sprintf("%s_%06d", tag, seq_len(nrow(meta))))
  log("\n=====", tag, "UCASpatial-style WNNLS on", ncol(X), "spots/bins =====")
  res <- ucasp_wnnls(X, model)
  out <- cbind(meta, as.data.frame(res$props))
  write.csv(out, file.path(OUT, sprintf("deconv_%s_ucasp_props.csv", tag)), row.names = FALSE)
  if ("MAIT" %in% names(out)) {
    for (s in sort(unique(out$sample))) {
      d <- out[out$sample == s, ]
      log(sprintf("  %s: n=%d MAIT mean=%.5f p95=%.5f >0.01=%.3f >0.05=%.3f max=%.4f",
                  s, nrow(d), mean(d$MAIT), quantile(d$MAIT, .95),
                  mean(d$MAIT > 0.01), mean(d$MAIT > 0.05), max(d$MAIT)))
    }
  }
  invisible(out)
}
u_v2 <- do_one("v2", "v2_counts.mtx", "v2_meta.csv")
u_hd <- do_one("hd32", "hd32_counts.mtx", "hd32_meta.csv")
log("\nDONE")
