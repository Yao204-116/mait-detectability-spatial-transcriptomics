# RCTD (spacexr 2.2.1) + UCASpatial (v1.6.0, Seurat6-patched) rescue experiment
suppressPackageStartupMessages({
  library(Matrix)
  library(spacexr)
  library(Seurat)
  library(UCASpatial)
})
BASE <- "data/deconv"
OUT  <- "data/results"
set.seed(42)
log <- function(...) cat(..., "\n", sep = "")

read_m <- function(fn) {
  m <- readMM(file.path(BASE, fn))
  as(m, "CsparseMatrix")
}
genes_all <- readLines(file.path(BASE, "genes.txt"))
keep_g <- !duplicated(genes_all)
genes <- genes_all[keep_g]
ref <- read_m("ref_counts.mtx")[keep_g, ]
rmeta <- read.csv(file.path(BASE, "ref_meta.csv"), stringsAsFactors = FALSE)
stopifnot(ncol(ref) == nrow(rmeta), nrow(ref) == length(genes))
dimnames(ref) <- list(genes, paste0(rmeta$rep, "_", rmeta$barcode))

log("REF", nrow(ref), "x", ncol(ref), "labels:", paste(names(table(rmeta$label)), table(rmeta$label), sep = "=", collapse = ","))
numi_ref <- as.numeric(colSums(ref)); names(numi_ref) <- colnames(ref)
ct_ref <- factor(rmeta$label, levels = c("MAIT", "other_T", "NK", "Myeloid"))
names(ct_ref) <- colnames(ref)
RCTD_ref <- Reference(counts = ref, cell_types = ct_ref, nUMI = numi_ref,
                      require_int = TRUE, n_max_cells = 10000, min_UMI = 100)
log("Reference object built:", length(RCTD_ref@cell_types))

run_one <- function(tag, mfile, metafile, umi_min = 50) {
  X <- read_m(mfile)[keep_g, ]
  meta <- read.csv(file.path(BASE, metafile), stringsAsFactors = FALSE)
  stopifnot(ncol(X) == nrow(meta), nrow(X) == nrow(ref))
  colnames(X) <- sprintf("%s_%06d", tag, seq_len(nrow(meta)))
  rownames(X) <- genes
  coords <- if (all(c("array_row", "array_col") %in% names(meta))) {
    data.frame(x = meta$array_col, y = meta$array_row)
  } else {
    data.frame(x = meta$c32, y = meta$r32)
  }
  rownames(coords) <- colnames(X)
  log("\n=====", tag, "RCTD on", ncol(X), "spots/bins =====")
  numi_sp <- as.numeric(colSums(X)); names(numi_sp) <- colnames(X)
  sp <- SpatialRNA(coords = coords, counts = X, nUMI = numi_sp, require_int = TRUE)
  rctd <- create.RCTD(sp, RCTD_ref, UMI_min = umi_min, CELL_MIN_INSTANCE = 25, max_cores = 2)
  rctd <- run.RCTD(rctd, doublet_mode = "full")
  w <- rctd@results$weights
  cnames <- colnames(w)
  log("RCTD weights dim:", paste(dim(w), collapse = "x"), "cols:", paste(cnames, collapse = ","))
  idx <- as.integer(sub(paste0("^", tag, "_"), "", rownames(w)))
  out <- cbind(meta[idx, ], as.data.frame(as.matrix(w)))
  write.csv(out, file.path(OUT, sprintf("deconv_%s_rctd_weights.csv", tag)), row.names = FALSE)
  # UCASpatial-style entropy-weighted NNLS is implemented separately in run_ucasp_impl.R
  # (official UCASpatial v1.6.0 requires RcppML >= 0.5.6, unavailable on this Windows R 4.5.1)
  if (FALSE) {
  log("-----", tag, "UCASpatial -----")
  bc <- sprintf("sp_%06d", seq_len(nrow(meta)))
  rbc <- sprintf("rc_%06d", seq_len(nrow(rmeta)))
  sc_meta <- rmeta; rownames(sc_meta) <- rbc
  sp_meta <- meta; rownames(sp_meta) <- bc
  sc_ref <- CreateSeuratObject(counts = ref, meta.data = sc_meta, assay = "RNA")
  st_vis <- CreateSeuratObject(counts = X, meta.data = sp_meta, assay = "Spatial")
  Idents(sc_ref) <- "label"
  uc <- tryCatch(
    UCASpatial_deconv_Seuratv5(sc_ref = sc_ref, st_vis = st_vis, clust_vr = "label",
                              assay = "RNA", meta.filter = FALSE, downsample_n = 1,
                              n_cluster = 100, random.seed = 42, normalize = "uv",
                              output_path = file.path(BASE, paste0("tmp_", tag)),
                              cos.filter = TRUE, weight.strategy = "ent"),
    error = function(e) { log("UCASpatial ERROR:", conditionMessage(e)); NULL })
  if (!is.null(uc)) {
    log("UCASpatial result names:", paste(names(uc), collapse = ","))
    for (nm in names(uc)) {
      obj <- uc[[nm]]
      if (is.data.frame(obj) || is.matrix(obj)) log("  ", nm, "dim", paste(dim(obj), collapse = "x"))
    }
    saveRDS(uc, file.path(OUT, sprintf("deconv_%s_ucaspatial.rds", tag)))
  }
  }
  invisible(list(rctd = w, uc = NULL))
}

only <- Sys.getenv("ONLY", "")
res_v2 <- if (only != "hd32") run_one("v2", "v2_counts.mtx", "v2_meta.csv", umi_min = 50) else NULL
res_hd <- if (only != "v2" && file.exists(file.path(BASE, "hd32_counts.mtx"))) {
  run_one("hd32", "hd32_counts.mtx", "hd32_meta.csv", umi_min = 100)
} else NULL

# ---- Summary of RCTD MAIT weights ----
for (tag in c("v2", "hd32")) {
  f <- file.path(OUT, sprintf("deconv_%s_rctd_weights.csv", tag))
  d <- read.csv(f, stringsAsFactors = FALSE)
  if ("MAIT" %in% names(d)) {
    log("\nRCTD MAIT summary -", tag)
    print(aggregate(MAIT ~ sample, d, function(x) c(n = length(x), mean = mean(x),
          p_gt_0.01 = mean(x > 0.01), p_gt_0.05 = mean(x > 0.05), max = max(x))))
    write.csv(d, f, row.names = FALSE)
  }
}
log("\nDONE")
