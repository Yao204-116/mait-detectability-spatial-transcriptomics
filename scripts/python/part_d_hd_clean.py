# -*- coding: utf-8 -*-
"""Clean, depth-controlled Visium HD MAIT-like comparison: raw-UMI T-cell bins in matched UMI window."""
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
CORE6 = ["KLRB1", "SLC4A10", "IL18RAP", "IL18R1", "CCR6", "CXCR6"]
TCORE7 = ["CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "CD247"]


def log(m):
    print(m, flush=True)


def morans_i(vals, r, c):
    v = vals - vals.mean()
    den = (v ** 2).sum()
    if den <= 0:
        return np.nan
    pos = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(r, c))}
    num, pairs = 0.0, 0
    for i, (a, b) in enumerate(zip(r, c)):
        for dr, dc in ((0, 1), (0, -1), (1, 0), (-1, 0), (1, 1), (1, -1), (-1, 1), (-1, -1)):
            j = pos.get((int(a) + dr, int(b) + dc))
            if j is not None:
                num += v[i] * v[j]
                pairs += 1
    return (len(v) / max(pairs, 1)) * num / den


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
    return X[idx[ok]], names, row[idx[ok]], col[idx[ok]]


def gene_cols(names, genes):
    d = {g: i for i, g in enumerate(names)}
    return [d[g] for g in genes if g in d]


if __name__ == "__main__":
    store = {}
    summary = []
    for name in ["P1CRC", "P3NAT"]:
        X, names, row, col = load(name)
        d = {g: i for i, g in enumerate(names)}
        tot = np.asarray(X.sum(axis=1)).ravel()
        c6 = gene_cols(names, CORE6)
        t7 = gene_cols(names, TCORE7)
        core_umi = np.asarray(X[:, c6].sum(axis=1)).ravel()
        tcore_umi = np.asarray(X[:, t7].sum(axis=1)).ravel()
        n_core_genes = np.asarray((X[:, c6] > 0).sum(axis=1)).ravel()
        cd3 = gene_cols(names, ["CD3D", "CD3E", "CD3G", "TRAC"])
        n_cd3_genes = np.asarray((X[:, cd3] > 0).sum(axis=1)).ravel()

        # matched UMI window + strict T-cell bin definition
        win = (tot >= 50) & (tot <= 250)
        tbin = win & (n_cd3_genes >= 2) & (tcore_umi >= 2)
        ratio = core_umi / np.maximum(tcore_umi, 1)
        z = (core_umi[tbin] - core_umi[tbin].mean()) / max(core_umi[tbin].std(), 1e-9)
        hot = z > 2
        det = {g: round(100 * float((np.asarray(X[tbin, d[g]].todense()).ravel() > 0).mean()), 2)
               for g in CORE6 + ["ZBTB16"] if g in d}
        rec = {"sample": name, "bins_in_window": int(win.sum()), "n_tbin": int(tbin.sum()),
               "pct_tbin": round(100 * tbin.mean(), 3),
               "median_umi_tbin": round(float(np.median(tot[tbin])), 1),
               "median_tcore_umi": round(float(np.median(tcore_umi[tbin])), 1),
               "core_umi_mean": round(float(core_umi[tbin].mean()), 3),
               "core_per_tcore": round(float(core_umi[tbin].sum() / max(tcore_umi[tbin].sum(), 1)), 4),
               "pct_tbin_core_ge1": round(100 * float((core_umi[tbin] >= 1).mean()), 2),
               "pct_tbin_core_ge2": round(100 * float((core_umi[tbin] >= 2).mean()), 2),
               "hotspot_z2": int(hot.sum()), "pct_hotspot_z2": round(100 * float(hot.mean()), 2),
               "moranI_core_umi": round(morans_i(core_umi[tbin], row[tbin], col[tbin]), 3),
               "moranI_z": round(morans_i(z, row[tbin], col[tbin]), 3)}
        rec.update({"det_" + k: v for k, v in det.items()})
        summary.append(rec)
        log("\n=== %s ===" % name)
        log(str(rec))
        df = pd.DataFrame({"barcode_idx": np.where(tbin)[0], "row": row[tbin], "col": col[tbin],
                           "pxl_row": np.asarray(pos["pxl_row_in_fullres"])[tbin] if False else np.nan,
                           "tot": tot[tbin], "tcore_umi": tcore_umi[tbin],
                           "core_umi": core_umi[tbin], "ratio": ratio[tbin], "core_z": z})
        df.to_csv(os.path.join(OUT, "gse280315_%s_tbins_clean.csv" % name), index=False)
        store[name] = (df, row[tbin], col[tbin], z)

    tab = pd.DataFrame(summary)
    tab.to_csv(os.path.join(OUT, "gse280315_hd_clean_diagnostics.csv"), index=False)
    log("\n=== FINAL CLEAN DIAGNOSTICS ===\n" + tab.to_string(index=False))

    a, b = summary[0], summary[1]
    c1 = int(round(a["pct_tbin_core_ge1"] / 100 * a["n_tbin"]))
    c2 = int(round(b["pct_tbin_core_ge1"] / 100 * b["n_tbin"]))
    orr, p = fisher_exact([[c1, a["n_tbin"] - c1], [c2, b["n_tbin"] - c2]])
    log("\nFisher on core>=1 detection in T-bins: OR(P1CRC/P3NAT)=%.3f p=%.3g" % (orr, p))

    # figure: spatial core_umi z in T-bins, matched UMI window
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    for j, name in enumerate(["P1CRC", "P3NAT"]):
        df = store[name][0]
        sc = axes[j].scatter(df["col"], -df["row"], c=df["core_z"], s=1.0, cmap="coolwarm", vmin=-2, vmax=3)
        axes[j].set_title("%s  T-cell bins (UMI 50-250): MAIT core6 z" % name, fontsize=10)
        axes[j].set_xlabel("8um bin col"); axes[j].set_ylabel("8um bin row")
        plt.colorbar(sc, ax=axes[j], fraction=0.046, label="z (raw core6 UMI)")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "gse280315_hd_clean_spatial.png"), dpi=150)
    plt.close()
    log("DONE")
