# UCASpatial-style entropy-weighted NNLS deconvolution
# Core algorithm of Xu et al., Nat Commun 2026 (cGEP -> Shannon entropy weights -> WNNLS)
# implemented in R with nnls 2.0 because the official package requires RcppML >= 0.5.6.
suppressPackageStartupMessages({library(Matrix); library(Seurat); library(nnls)})

build_cgep <- function(ref, rmeta, markers_per_type = 300, ent_threshold = 0.5) {
  # ref: genes x cells (dgCMatrix, raw integer counts), rownames=genes, colnames=barcodes
  tot <- as.numeric(colSums(ref))
  cp10k <- ref %*% Matrix::Diagonal(x = 1e4 / tot)
  types <- as.character(rmeta$label)
  names(types) <- colnames(ref)
  # mean linear CP10K profile per cell type
  M_all <- sapply(sort(unique(types)), function(ct) {
    idx <- which(types == ct)
    as.numeric(rowMeans(cp10k[, idx, drop = FALSE]))
  })
  rownames(M_all) <- rownames(ref)
  # Shannon entropy-based gene weights across cell types (UCASpatial Step1.2)
  P <- M_all / pmax(rowSums(M_all), 1e-12)
  K <- ncol(P)
  H <- -rowSums(P * log2(P + 1e-12), na.rm = TRUE) / log2(K)
  w <- 1 - H
  w[!is.finite(w)] <- 0
  # marker pre-selection via Seurat FindAllMarkers (log1p data layer)
  rmeta <- rmeta; rownames(rmeta) <- colnames(ref)
  sc <- CreateSeuratObject(counts = ref, meta.data = rmeta, assay = "RNA")
  sc <- NormalizeData(sc, verbose = FALSE)
  Idents(sc) <- "label"
  mk <- FindAllMarkers(sc, assay = "RNA", layer = "data", only.pos = TRUE,
                       min.pct = 0.1, logfc.threshold = 0.15, verbose = FALSE)
  sel <- c()
  for (ct in sort(unique(types))) {
    d <- mk[mk$cluster == ct, ]
    if (nrow(d) > 0) sel <- c(sel, d$gene[order(-d$avg_log2FC)][seq_len(min(markers_per_type, nrow(d)))])
  }
  sel <- unique(sel)
  keep <- sel[w[sel] > ent_threshold]
  cat(sprintf("cGEP: markers=%d, entropy-filtered (>%.2f)=%d, types=%s\n",
              length(sel), ent_threshold, length(keep), paste(colnames(M_all), collapse = ",")))
  list(M = M_all[keep, , drop = FALSE], w = w[keep], ref_mean = M_all, w_all = w)
}

ucasp_wnnls <- function(X, model) {
  # X: genes x spots (dgCMatrix), raw counts; rownames must match model$M
  common <- intersect(rownames(X), rownames(model$M))
  M <- model$M[common, , drop = FALSE]
  sw <- sqrt(model$w[common])
  A <- M * sw
  Xs <- X[common, , drop = FALSE]
  n <- ncol(Xs); K <- ncol(M)
  W <- matrix(0, nrow = n, ncol = K, dimnames = list(colnames(Xs), colnames(M)))
  for (j in seq_len(n)) {
    b <- as.numeric(Xs[, j]) * sw
    if (sum(b) <= 0) next
    fit <- nnls::nnls(A = A, b = b)
    W[j, ] <- fit$x
  }
  list(weights = W, props = W / pmax(rowSums(W), 1e-12))
}
