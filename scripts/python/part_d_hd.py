# -*- coding: utf-8 -*-
"""Visium HD 8 um bin MAIT-like analysis: P1CRC vs P3NAT (GSE280315)."""
import os, re, glob, gzip
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
from scipy.stats import mannwhitneyu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.environ.get("MAIT_DATA_ROOT", "data")
D = os.path.join(BASE, "GSE280315")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

CORE = ["ZBTB16", "KLRB1", "SLC4A10", "IL18RAP", "IL18R1", "CCR6", "CXCR6"]
CORE_NOZ = ["KLRB1", "SLC4A10", "IL18RAP", "IL18R1", "CCR6", "CXCR6"]
TCORE = ["CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "CD247"]
EFF = ["GNLY", "NKG7", "GZMB", "PRF1", "IFNG", "CCL3", "CCL4", "TNF"]
NK = ["NKG7", "GNLY", "KLRD1", "NCAM1", "FCGR3A", "KLRF1"]
EPI = ["EPCAM", "KRT8", "KRT18", "KRT19"]


def log(m):
    print(m, flush=True)


def gscore(Xn, names, genes):
    d = {g: i for i, g in enumerate(names)}
    ok = [d[g] for g in genes if g in d]
    if not ok:
        return np.zeros(Xn.shape[0]), []
    return np.asarray(Xn[:, ok].toarray().mean(axis=1)).ravel(), [g for g in genes if g in d]


def morans_i(vals, r, c):
    v = vals - vals.mean()
    den = (v ** 2).sum()
    if den <= 0:
        return np.nan
    pos = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(r, c))}
    num = 0.0
    pairs = 0
    for i, (a, b) in enumerate(zip(r, c)):
        for dr, dc in ((0, 1), (0, -1), (1, 0), (-1, 0), (1, 1), (1, -1), (-1, 1), (-1, -1)):
            j = pos.get((int(a) + dr, int(b) + dc))
            if j is not None:
                num += v[i] * v[j]
                pairs += 1
    return (len(v) / max(pairs, 1)) * num / den


def load_pos(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as f:
        pos = pd.read_parquet(f)
    return pos


def analyze_sample(name):
    h5f = glob.glob(os.path.join(D, "*%s_filtered_feature_bc_matrix.h5" % name))[0]
    posf = glob.glob(os.path.join(D, "*%s_tissue_positions.parquet.gz" % name))[0]
    log("\n=== %s ===" % name)
    with h5py.File(h5f, "r") as f:
        g = f["matrix"]
        bcs = np.array([x.decode() if isinstance(x, bytes) else x for x in g["barcodes"][:]])
        names = np.array([x.decode() if isinstance(x, bytes) else x for x in g["features"]["name"][:]])
        X = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                          shape=(int(g["shape"][1]), int(g["shape"][0])))
    log("raw h5: %d bins x %d genes, nnz=%d" % (X.shape[0], X.shape[1], X.nnz))
    log("barcode examples: %s" % bcs[:3].tolist())

    # detect bin size from barcode
    pat = re.compile(r"^s_(\d{3})um_(\d+)_(\d+)(?:-\d+)?$")
    parsed = [pat.match(b) for b in bcs]
    sizes = sorted(set(m.group(1) for m in parsed if m))
    log("bin sizes in h5: %s" % sizes)
    if "008" in sizes:
        keep = np.array([m is not None and m.group(1) == "008" for m in parsed])
    else:
        keep = np.array([m is not None for m in parsed])
    bcs = bcs[keep]
    X = X[keep]
    parsed = [m for m, k in zip(parsed, keep) if k]
    row = np.array([int(m.group(2)) for m in parsed], dtype=int)
    col = np.array([int(m.group(3)) for m in parsed], dtype=int)
    log("selected %s um bins: %d" % ("008" if "008" in sizes else sizes[0], X.shape[0]))

    # join tissue positions
    pos = load_pos(posf)
    log("pos columns: %s ; rows=%d" % (list(pos.columns), len(pos)))
    bcol = "barcode" if "barcode" in pos.columns else pos.columns[0]
    pos = pos.rename(columns={bcol: "barcode"})
    if "in_tissue" in pos.columns:
        pos = pos[pos["in_tissue"].astype(str).isin(["1", "True", "true"])]
    bmap = {b: i for i, b in enumerate(bcs)}
    idx = np.array([bmap.get(b, -1) for b in pos["barcode"].astype(str)], dtype=int)
    ok = idx >= 0
    log("position match: %d / %d" % (ok.sum(), len(pos)))
    pos = pos[ok].reset_index(drop=True)
    X = X[idx[ok]]
    row, col = row[idx[ok]], col[idx[ok]]
    bcs = bcs[idx[ok]]

    tot = np.asarray(X.sum(axis=1)).ravel()
    Xn = X.multiply((1e4 / np.maximum(tot, 1))[:, None]).tocsr()
    Xn.data = np.log1p(Xn.data)

    core, core_g = gscore(Xn, names, CORE)
    core_noz, _ = gscore(Xn, names, CORE_NOZ)
    tcore, _ = gscore(Xn, names, TCORE)
    eff, _ = gscore(Xn, names, EFF)
    nk, _ = gscore(Xn, names, NK)
    epi, _ = gscore(Xn, names, EPI)
    pos["barcode"], pos["row"], pos["col"] = bcs, row, col
    pos["total_umi"] = tot
    pos["core"], pos["core_noz"], pos["tcore"] = core, core_noz, tcore
    pos["eff"], pos["nk"], pos["epi"] = eff, nk, epi

    # T-cell-rich bins: top 25% tcore with >=50 UMI
    cand = (tot >= 50) & (tcore > 0)
    thr = np.percentile(tcore[cand], 75) if cand.sum() > 100 else np.percentile(tcore, 75)
    tmask = (tot >= 50) & (tcore >= thr)
    z = (core[tmask] - core[tmask].mean()) / max(core[tmask].std(), 1e-9)
    z2 = (core_noz[tmask] - core_noz[tmask].mean()) / max(core_noz[tmask].std(), 1e-9)
    pos["core_z"] = np.nan
    pos["core_noz_z"] = np.nan
    pos.loc[tmask, "core_z"] = z
    pos.loc[tmask, "core_noz_z"] = z2
    pos["t_rich"] = tmask

    # 32 um meta-bins (4x4 aggregation of 8 um bins), only for T-cell-rich bins
    mb = (row // 4).astype(str) + "_" + (col // 4).astype(str)
    tmp = pd.DataFrame({"mb": mb[tmask], "core": core[tmask], "tcore": tcore[tmask],
                        "core_noz": core_noz[tmask], "tot": tot[tmask]})
    agg = tmp.groupby("mb").agg(n_bin=("core", "size"), core=("core", "mean"),
                                tcore=("tcore", "mean"), core_noz=("core_noz", "mean"),
                                tot=("tot", "sum")).reset_index()
    agg["core_z"] = (agg["core"] - agg["core"].mean()) / max(agg["core"].std(), 1e-9)
    agg["core_noz_z"] = (agg["core_noz"] - agg["core_noz"].mean()) / max(agg["core_noz"].std(), 1e-9)
    agg[["mb_r", "mb_c"]] = agg["mb"].str.split("_", expand=True).astype(int)

    res = {
        "sample": name, "bins_8um": len(pos), "median_umi": float(np.median(tot)),
        "tcore_mean": round(tcore.mean(), 4), "tcore_p75": round(thr, 4),
        "n_t_rich": int(tmask.sum()), "pct_t_rich": round(100 * tmask.mean(), 2),
        "core_mean": round(core.mean(), 4), "core_noz_mean": round(core_noz.mean(), 4),
        "core_z_max": round(float(np.nanmax(z)), 2), "core_noz_z_max": round(float(np.nanmax(z2)), 2),
        "n_hotspot_z2": int((z > 2).sum()), "pct_hotspot_z2_of_trich": round(100 * (z > 2).mean(), 2),
        "n_hotspot_noz_z2": int((z2 > 2).sum()),
        "corr_core_tcore": round(np.corrcoef(core, tcore)[0, 1], 3),
        "corr_corenoz_tcore": round(np.corrcoef(core_noz, tcore)[0, 1], 3),
        "corr_core_epi": round(np.corrcoef(core, epi)[0, 1], 3),
        "moranI_core_z": round(morans_i(np.nan_to_num(pos["core_z"].values), row, col), 3),
        "moranI_corenoz_z": round(morans_i(np.nan_to_num(pos["core_noz_z"].values), row, col), 3),
        "moranI_32um_corenoz_z": round(morans_i(agg["core_noz_z"].values, agg["mb_r"].values, agg["mb_c"].values), 3),
        "n_32um_metabins": len(agg),
    }
    log("RESULT: " + str(res))
    pos.to_csv(os.path.join(OUT, "gse280315_%s_bins8um.csv" % name), index=False)
    agg.to_csv(os.path.join(OUT, "gse280315_%s_metabins32um.csv" % name), index=False)
    return pos, agg, res


if __name__ == "__main__":
    allres = []
    store = {}
    for name in ["P1CRC", "P3NAT"]:
        p, a, r = analyze_sample(name)
        allres.append(r)
        store[name] = (p, a)
    tab = pd.DataFrame(allres)
    tab.to_csv(os.path.join(OUT, "gse280315_hd_diagnostics.csv"), index=False)
    log("\n=== FINAL HD DIAGNOSTICS ===\n" + tab.to_string(index=False))

    # composite figure: 8um T-restricted core z (no ZBTB16) + 32um metabin z
    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    for j, name in enumerate(["P1CRC", "P3NAT"]):
        p, a = store[name]
        cx = "pxl_col_in_fullres" if "pxl_col_in_fullres" in p.columns else ("pxl_col" if "pxl_col" in p.columns else "col")
        cy = "pxl_row_in_fullres" if "pxl_row_in_fullres" in p.columns else ("pxl_row" if "pxl_row" in p.columns else "row")
        z = p["core_noz_z"].fillna(0).values
        sc = axes[0, j].scatter(p[cx], -p[cy], c=z, s=0.35, cmap="coolwarm", vmin=-2.5, vmax=2.5)
        axes[0, j].set_title("%s  8um bins: MAIT core z (excl. ZBTB16, T-rich)" % name, fontsize=10)
        axes[0, j].axis("off")
        sc2 = axes[1, j].scatter(a["mb_c"], -a["mb_r"], c=a["core_noz_z"], s=1.2,
                                 cmap="coolwarm", vmin=-2.5, vmax=2.5)
        axes[1, j].set_title("%s  32um meta-bins: MAIT core z (T-rich)" % name, fontsize=10)
        axes[1, j].axis("off")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "gse280315_hd_composite.png"), dpi=150)
    plt.close()
    log("DONE")
