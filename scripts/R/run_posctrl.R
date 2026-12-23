# Positive control: in-silico pseudo-spots with known MAIT fraction (3/5/10%)
suppressPackageStartupMessages({
  library(Matrix)
  library(spacexr)
  library(Seurat)
})
source(file.path(Sys.getenv("MAIT_REPO_ROOT", "."), "scripts/R/ucasp_core.R"))
BASE <- "data/deconv"
OUT  <- "data/results"
set.seed(123)
log <- function(...) cat(..., "\n", sep = "")

read_m <- function(fn) {
  m <- readMM(file.path(BASE, fn))
  as(m, "CsparseMatrix")
}
genes_all <- readLines(file.path(BASE, "genes.txt"))
keep_g <- !duplicated(genes_all)
genes <- genes_all[keep_g]
ref_tr <- read_m("ref_train_counts.mtx")[keep_g, ]
rmeta_tr <- read.csv(file.path(BASE, "ref_train_meta.csv"), stringsAsFactors = FALSE)
test <- read_m("ref_test_counts.mtx")[keep_g, ]
rmeta_te <- read.csv(file.path(BASE, "ref_test_meta.csv"), stringsAsFactors = FALSE)
dimnames(ref_tr) <- list(genes, paste0("tr_", seq_len(ncol(ref_tr))))
dimnames(test) <- list(genes, paste0("te_", seq_len(ncol(test))))
log("TRAIN", nrow(ref_tr), "x", ncol(ref_tr), "TEST", nrow(test), "x", ncol(test))

# held-out test cells, T-cell compartment only
i_mait <- which(rmeta_te$label == "MAIT")
i_other <- which(rmeta_te$label == "other_T")
log("test MAIT", length(i_mait), "other_T", length(i_other))

# Build pseudo-spots: 100 per target fraction, 60 cells each, scaled to target UMI depth
make_pseudo <- function(frac, n_spot = 100, n_cell = 60, target_umi = 20000) {
  out <- sp.csr_matrix <- NULL
  meta <- data.frame()
  for (s in seq_len(n_spot)) {
    k <- max(1, round(n_cell * frac))
    pick <- c(sample(i_mait, k, replace = TRUE), sample(i_other, n_cell - k, replace = TRUE))
    v <- as.numeric(rowSums(test[, pick]))
    tot <- sum(v)
    if (tot > 0) v <- round(v * target_umi / tot)
    out <- cbind(out, Matrix(v, sparse = TRUE))
    meta <- rbind(meta, data.frame(spot = sprintf("ps_%03d_%03d", round(frac * 100), s),
                                   true_mait = sum(rmeta_te$label[pick] == "MAIT") / n_cell,
                                   target_frac = frac, n_mait = k, n_cell = n_cell, umi = sum(v)))
  }
  list(X = as(out, "dgCMatrix"), meta = meta)
}
sets <- lapply(c(0.03, 0.05, 0.10), function(f) make_pseudo(f))
Xp <- do.call(cbind, lapply(sets, `[[`, "X"))
mp <- do.call(rbind, lapply(sets, `[[`, "meta"))
rownames(Xp) <- rownames(ref_tr)
colnames(Xp) <- sprintf("ps_%06d", seq_len(nrow(mp)))
log("pseudo spots", ncol(Xp), "genes", nrow(Xp), "rownames_match",
    identical(rownames(Xp), rownames(ref_tr)), "overlap", length(intersect(rownames(Xp), rownames(ref_tr))))

# RCTD on pseudo-spots
numi_tr <- as.numeric(colSums(ref_tr)); names(numi_tr) <- colnames(ref_tr)
ct_tr <- factor(rmeta_tr$label, levels = c("MAIT", "other_T", "NK", "Myeloid"))
names(ct_tr) <- colnames(ref_tr)
RCTD_ref <- Reference(counts = ref_tr, cell_types = ct_tr, nUMI = numi_tr,
                      require_int = TRUE, n_max_cells = 10000, min_UMI = 100)
numi_p <- as.numeric(colSums(Xp)); names(numi_p) <- colnames(Xp)
coords <- data.frame(x = seq_len(nrow(mp)) %% 20, y = seq_len(nrow(mp)) %/% 20)
rownames(coords) <- colnames(Xp)
sp <- SpatialRNA(coords = coords, counts = Xp, nUMI = numi_p, require_int = TRUE)
rctd <- create.RCTD(sp, RCTD_ref, UMI_min = 100, CELL_MIN_INSTANCE = 20, max_cores = 2)
rctd <- run.RCTD(rctd, doublet_mode = "full")
w <- as.data.frame(as.matrix(rctd@results$weights))
idx <- as.integer(sub("^ps_", "", rownames(w)))
out <- cbind(mp[idx, ], w)
write.csv(out, file.path(OUT, "deconv_posctrl_rctd_weights.csv"), row.names = FALSE)
if ("MAIT" %in% names(out)) {
  for (f in sort(unique(out$target_frac))) {
    d <- out[out$target_frac == f, ]
    r <- cor(d$true_mait, d$MAIT)
    log(sprintf("RCTD frac=%.2f: mean_est=%.4f sd=%.4f detect>0.01=%.2f r=%.3f",
                f, mean(d$MAIT), sd(d$MAIT), mean(d$MAIT > 0.01), r))
  }
}

# UCASpatial-style entropy-weighted NNLS on pseudo-spots
model <- build_cgep(ref_tr, rmeta_tr)
uc <- ucasp_wnnls(Xp, model)
ucout <- cbind(mp, as.data.frame(uc$props))
write.csv(ucout, file.path(OUT, "deconv_posctrl_ucasp_props.csv"), row.names = FALSE)
if ("MAIT" %in% names(ucout)) {
  for (f in sort(unique(ucout$target_frac))) {
    d <- ucout[ucout$target_frac == f, ]
    log(sprintf("UCASP frac=%.2f: mean_est=%.4f sd=%.4f detect>0.01=%.2f r=%.3f",
                f, mean(d$MAIT), sd(d$MAIT), mean(d$MAIT > 0.01), cor(d$true_mait, d$MAIT)))
  }
}
log("POSCTRL DONE")
