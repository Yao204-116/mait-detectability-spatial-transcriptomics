# -*- coding: utf-8 -*-
"""Depth-matched / UMI-window sensitivity check for Visium HD MAIT-like signal (P1CRC vs P3NAT)."""
import os, re, glob, gzip
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
from scipy.stats import fisher_exact, mannwhitneyu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.environ.get("MAIT_DATA_ROOT", "data")
D = os.path.join(BASE, "GSE280315")
OUT = os.path.join(BASE, "results")
CORE_NOZ = ["KLRB1", "SLC4A10", "IL18RAP", "IL18R1", "CCR6", "CXCR6"]
TCORE = ["CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "CD247"]


def log(m):
    print(m, flush=True)


def load(name):
    h5f = glob.glob(os.path.join(D, "*%s_filtered_feature_bc_matrix.h5" % name))[0]
    posf = glob.glob(os.path.join(D, "*%s_tissue_positions.parquet.gz" % name))[0]
    with h5py.File(h5f, "r") as f:
        g = f["matrix"]
        bcs = np.array([x.decode() if isinstance(x, bytes) else x for x in g["barcodes"][:]])
        names = np.array([x.decode() if isinstance(x, bytes) else x for x in g["features"]["name"][:]])
        X = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                          shape=(int(g["shape"][1]), int(g["shape"][0])))
    pat = re.compile(r"^s_008um_(\d+)_(\d+)(?:-\d+)?$")
    parsed = [pat.match(b) for b in bcs]
    ok = np.array([m is not None for m in parsed])
    bcs, X = bcs[ok], X[ok]
    parsed = [m for m in parsed if m]
    row = np.array([int(m.group(1)) for m in parsed], dtype=int)
    col = np.array([int(m.group(2)) for m in parsed], dtype=int)
    with gzip.open(posf, "rb") as f:
        pos = pd.read_parquet(f)
    bmap = {b: i for i, b in enumerate(bcs)}
    idx = np.array([bmap.get(b, -1) for b in pos["barcode"].astype(str)], dtype=int)
    ok = idx >= 0
    pos = pos[ok].reset_index(drop=True)
    X = X[idx[ok]]
    row, col = row[idx[ok]], col[idx[ok]]
    tot = np.asarray(X.sum(axis=1)).ravel()
    return X, names, tot, row, col, pos


def cp10k(X, tot):
    Xn = X.multiply((1e4 / np.maximum(tot, 1))[:, None]).tocsr()
    Xn.data = np.log1p(Xn.data)
    return Xn


def scores(X, names, tot):
    Xn = cp10k(X, tot)
    d = {g: i for i, g in enumerate(names)}
    def sc(genes):
        ok = [d[g] for g in genes if g in d]
        return np.asarray(Xn[:, ok].toarray().mean(axis=1)).ravel()
    return sc(CORE_NOZ), sc(TCORE)


def eval_set(core, tcore, tot, row, col, mask, label):
    v = core[mask]
    z = (v - v.mean()) / max(v.std(), 1e-9)
    hot = z > 2
    return {"set": label, "n_bins": int(mask.sum()), "median_umi": round(float(np.median(tot[mask])), 1),
            "core_mean": round(float(v.mean()), 4), "hotspot_z2": int(hot.sum()),
            "pct_hotspot_z2": round(100 * float(hot.mean()), 2)}


if __name__ == "__main__":
    X1, names, tot1, r1, c1, pos1 = load("P1CRC")
    X2, _, tot2, r2, c2, pos2 = load("P3NAT")
    core1, tcore1 = scores(X1, names, tot1)
    core2, tcore2 = scores(X2, names, tot2)
    log("P1CRC total UMI median=%.1f ; P3NAT=%.1f" % (np.median(tot1), np.median(tot2)))

    # Strategy 1: common UMI window 50-250
    w1 = (tot1 >= 50) & (tot1 <= 250) & (tcore1 >= np.percentile(tcore1[(tot1 >= 50) & (tot1 <= 250)], 75))
    w2 = (tot2 >= 50) & (tot2 <= 250) & (tcore2 >= np.percentile(tcore2[(tot2 >= 50) & (tot2 <= 250)], 75))
    rows = [eval_set(core1, tcore1, tot1, r1, c1, w1, "P1CRC UMI50-250 T-rich"),
            eval_set(core2, tcore2, tot2, r2, c2, w2, "P3NAT UMI50-250 T-rich")]
    log("=== UMI 50-250 window ===")
    for r in rows:
        log(str(r))
    if w1.sum() > 10 and w2.sum() > 10:
        tab = [[rows[0]["hotspot_z2"], rows[0]["n_bins"] - rows[0]["hotspot_z2"]],
               [rows[1]["hotspot_z2"], rows[1]["n_bins"] - rows[1]["hotspot_z2"]]]
        orr, p = fisher_exact(tab)
        u = mannwhitneyu(core1[w1], core2[w2], alternative="greater")
        log("Fisher OR=%.3f p=%.3g ; Mann-Whitney core P1CRC>P3NAT p=%.3g" % (orr, p, u.pvalue))

    # Strategy 2: binomial thinning of P1CRC to P3NAT median depth
    p_thin = min(1.0, float(np.median(tot2) / np.median(tot1)))
    rng = np.random.default_rng(42)
    X1t = X1.copy()
    mask = rng.random(X1t.nnz) < p_thin
    X1t.data = X1t.data * mask
    X1t.eliminate_zeros()
    tot1t = np.asarray(X1t.sum(axis=1)).ravel()
    core1t, tcore1t = scores(X1t, names, tot1t)
    t1 = (tot1t >= 50) & (tcore1t >= np.percentile(tcore1t[tot1t >= 50], 75))
    t2 = (tot2 >= 50) & (tcore2 >= np.percentile(tcore2[tot2 >= 50], 75))
    rows += [eval_set(core1t, tcore1t, tot1t, r1, c1, t1, "P1CRC thinned(%.2f) T-rich UMI>=50" % p_thin),
             eval_set(core2, tcore2, tot2, r2, c2, t2, "P3NAT T-rich UMI>=50")]
    log("\n=== Binomial-thinned P1CRC (p=%.3f) vs P3NAT ===" % p_thin)
    for r in rows[2:]:
        log(str(r))
    tab2 = [[rows[2]["hotspot_z2"], rows[2]["n_bins"] - rows[2]["hotspot_z2"]],
            [rows[3]["hotspot_z2"], rows[3]["n_bins"] - rows[3]["hotspot_z2"]]]
    orr2, p2 = fisher_exact(tab2)
    log("Fisher OR=%.3f p=%.3g" % (orr2, p2))

    # Strategy 3: per-gene detection rate in UMI>=50 T-rich bins (raw counts, depth-robust)
    d = {g: i for i, g in enumerate(names)}
    det = {}
    for label, X, tcore, tot, mask in [("P1CRC", X1, tcore1, tot1, t1), ("P3NAT", X2, tcore2, tot2, t2)]:
        Xm = X[mask]
        det[label] = {g: round(100 * float((np.asarray(Xm[:, d[g]].todense()).ravel() > 0).mean()), 2)
                      for g in CORE_NOZ + ["ZBTB16"] + ["CD3D", "CD3E"] if g in d}
    dd = pd.DataFrame(det)
    dd.to_csv(os.path.join(OUT, "gse280315_hd_gene_detection.csv"))
    log("\n=== Gene detection rate (%%) in T-rich bins, UMI>=50 ===")
    log(dd.to_string())

    pd.DataFrame(rows).to_csv(os.path.join(OUT, "gse280315_hd_depth_matched.csv"), index=False)
    log("\nDONE")
