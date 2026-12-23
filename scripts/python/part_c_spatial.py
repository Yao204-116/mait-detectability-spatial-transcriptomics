# -*- coding: utf-8 -*-
"""Rigorous Visium V2 MAIT-like spatial diagnostics on GSE280313 (P2CRC / P3NAT / P5NAT)."""
import os, glob
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.environ.get("MAIT_DATA_ROOT", "data")
OUT = os.path.join(BASE, "results")
D = os.path.join(BASE, "GSE280313")

CORE = ["ZBTB16", "KLRB1", "SLC4A10", "IL18RAP", "IL18R1", "CCR6", "CXCR6"]
TCORE = ["CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "CD247"]
EFF = ["GNLY", "NKG7", "GZMB", "PRF1", "IFNG", "CCL3", "CCL4", "TNF"]
NK = ["NKG7", "GNLY", "KLRD1", "NCAM1", "FCGR3A", "KLRF1"]


def read_h5(path):
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        bcs = np.array([x.decode() if isinstance(x, bytes) else x for x in g["barcodes"][:]])
        names = np.array([x.decode() if isinstance(x, bytes) else x for x in g["features"]["name"][:]])
        X = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                          shape=(int(g["shape"][1]), int(g["shape"][0])))
    tot = np.asarray(X.sum(axis=1)).ravel()
    Xn = X.multiply((1e4 / np.maximum(tot, 1))[:, None]).tocsr()
    Xn.data = np.log1p(Xn.data)
    return Xn, names, bcs


def gscore(Xn, genes):
    d = {g: i for i, g in enumerate(names)}
    ok = [d[g] for g in genes if g in d]
    return np.asarray(Xn[:, ok].toarray().mean(axis=1)).ravel(), [g for g in genes if g in d]


def morans_i(vals, row, col):
    """Moran's I on 4-neighbour lattice of Visium array_row/array_col."""
    v = vals - vals.mean()
    denom = (v ** 2).sum()
    if denom <= 0:
        return np.nan
    pos = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(row, col))}
    num = 0.0
    pairs = 0
    for i, (r, c) in enumerate(zip(row, col)):
        for dr, dc in ((0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)):
            j = pos.get((int(r) + dr, int(c) + dc))
            if j is not None:
                num += v[i] * v[j]
                pairs += 1
    return (len(v) / max(pairs, 1)) * num / denom


rows = []
gene_rows = {}
store = {}
for h5f in sorted(glob.glob(os.path.join(D, "*filtered_feature_bc_matrix.h5"))):
    name = os.path.basename(h5f).split("_")[1]
    posf = glob.glob(os.path.join(D, "*%s_tissue_positions.csv.gz" % name))[0]
    Xn, names, bcs = read_h5(h5f)
    pos = pd.read_csv(posf, compression="gzip")
    pos = pos[pos["in_tissue"] == 1].reset_index(drop=True)
    bmap = {b: i for i, b in enumerate(bcs)}
    idx = np.array([bmap.get(b, -1) for b in pos["barcode"]], dtype=int)
    ok = idx >= 0
    pos = pos[ok].reset_index(drop=True)
    Xn = Xn[idx[ok]]
    core, core_g = gscore(Xn, CORE)
    tcore, tcore_g = gscore(Xn, TCORE)
    eff, _ = gscore(Xn, EFF)
    nk, _ = gscore(Xn, NK)
    pos["core"], pos["tcore"], pos["eff"], pos["nk"] = core, tcore, eff, nk
    for g in core_g:
        gene_rows[(name, g)] = float(np.asarray(Xn[:, names.tolist().index(g)].toarray()).ravel().mean())

    # T-cell-restricted: top 25% T-core spots
    thr = np.percentile(tcore, 75)
    tmask = tcore >= thr
    # z-score core within T-cell spots, using only T-relevant genes (drop SLC4A10 for diagnostic)
    core_t, core_tg = gscore(Xn, [g for g in CORE if g != "SLC4A10"])
    z = (core_t[tmask] - core_t[tmask].mean()) / max(core_t[tmask].std(), 1e-9)
    pos["core_t_z"] = np.nan
    pos.loc[tmask, "core_t_z"] = z

    # correlation with T-cell content
    r_t = np.corrcoef(core, tcore)[0, 1]
    r_nk = np.corrcoef(core, nk)[0, 1]
    # core-high spots: how many lack T-cell signal
    hi = core >= np.percentile(core, 90)
    frac_t_among_hi = float(tmask[hi].mean())
    mi_all = morans_i(core, pos["array_row"], pos["array_col"])
    mi_t = morans_i(np.nan_to_num(pos["core_t_z"].values), pos["array_row"], pos["array_col"])

    rows.append({"sample": name, "spots": len(pos),
                 "core_mean": round(core.mean(), 4), "core_p95": round(np.percentile(core, 95), 4),
                 "tcore_mean": round(tcore.mean(), 4), "tcore_p75": round(thr, 4),
                 "eff_mean": round(eff.mean(), 4), "nk_mean": round(nk.mean(), 4),
                 "corr_core_tcore": round(r_t, 3), "corr_core_nk": round(r_nk, 3),
                 "frac_Tcore_in_top10pct_core": round(frac_t_among_hi, 3),
                 "moranI_core": round(mi_all, 3), "moranI_coreT": round(mi_t, 3),
                 "coreT_z_max": round(np.nanmax(pos["core_t_z"].values), 2)})
    store[name] = pos

tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "gse280313_spatial_diagnostics.csv"), index=False)
print("=== Visium spatial diagnostics ===")
print(tab.to_string(index=False))

gd = pd.DataFrame([{"sample": k[0], "gene": k[1], "mean_log1p_cp10k": round(v, 4)}
                   for k, v in gene_rows.items()]).pivot(index="gene", columns="sample", values="mean_log1p_cp10k")
gd.to_csv(os.path.join(OUT, "gse280313_core_gene_expression.csv"))
print("\n=== Core gene expression (all spots, mean log1p CP10K) ===")
print(gd.to_string())

# composite figure: top row raw core (shared scale), bottom row T-restricted z-score
fig, axes = plt.subplots(2, 3, figsize=(12, 7.5))
vmax = max(tab["core_p95"].max(), 0.3)
for j, name in enumerate(["P2CRC", "P3NAT", "P5NAT"]):
    p = store[name]
    cx, cy = "pxl_col_in_fullres", "pxl_row_in_fullres"
    sc = axes[0, j].scatter(p[cx], -p[cy], c=p["core"], s=1.6, cmap="magma", vmin=0, vmax=vmax)
    axes[0, j].set_title("%s  MAIT core (all spots)" % name, fontsize=10)
    axes[0, j].axis("off")
    if j == 2:
        plt.colorbar(sc, ax=axes[0, j], fraction=0.046, label="mean log1p CP10K")
    z = p["core_t_z"].fillna(0).values
    sc2 = axes[1, j].scatter(p[cx], -p[cy], c=z, s=1.6, cmap="coolwarm", vmin=-2.5, vmax=2.5)
    axes[1, j].set_title("%s  MAIT core z (T-cell-rich spots)" % name, fontsize=10)
    axes[1, j].axis("off")
    if j == 2:
        plt.colorbar(sc2, ax=axes[1, j], fraction=0.046, label="z-score within top 25% T-core")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "gse280313_spatial_composite.png"), dpi=150)
plt.close()
print("\nSAVED composite figure")
