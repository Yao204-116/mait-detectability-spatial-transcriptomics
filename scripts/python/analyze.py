# -*- coding: utf-8 -*-
"""MAIT-like cell pilot analysis on GSE280312 + GSE280313 + GSE164522 (VDJ/metadata)."""
import os, glob, gzip, json
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.environ.get("MAIT_DATA_ROOT", "data")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

MAIT_J = {"TRAJ33", "TRAJ12", "TRAJ20"}
CORE = ["ZBTB16", "KLRB1", "SLC4A10", "IL18RAP", "IL18R1", "CCR6", "CXCR6"]
EFFECTOR = ["GNLY", "NKG7", "GZMB", "PRF1", "IFNG", "CCL3", "CCL4", "TNF"]
TCORE = ["CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "CD247"]
EXCLUDE = ["CD4", "FOXP3", "IL17A", "RORC", "TRDC", "TRGC1", "TRGC2", "MS4A1", "LYZ", "S100A8", "S100A9"]


def log(msg):
    print(msg, flush=True)


def read_10x_h5(path):
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        barcodes = np.array([x.decode() if isinstance(x, bytes) else x for x in g["barcodes"][:]])
        feats = g["features"]
        names = np.array([x.decode() if isinstance(x, bytes) else x for x in feats["name"][:]])
        ftype = None
        if "feature_type" in feats:
            ftype = np.array([x.decode() if isinstance(x, bytes) else x for x in feats["feature_type"][:]])
        data = g["data"][:]
        indices = g["indices"][:]
        indptr = g["indptr"][:]
        shape = g["shape"][:]
    X = sp.csr_matrix((data, indices, indptr), shape=(int(shape[1]), int(shape[0])))
    return X, names, barcodes, ftype


def cp10k_log(X):
    totals = np.asarray(X.sum(axis=1)).ravel()
    scale = 1e4 / np.maximum(totals, 1)
    Xn = X.multiply(scale[:, None]).tocsr()
    Xn.data = np.log1p(Xn.data)
    return Xn


def gene_score(Xn, names, genes, barcodes=None):
    idx = [i for i, g in enumerate(genes) if g in set(names)]
    if not idx:
        return np.zeros(Xn.shape[0])
    name2i = {n: i for i, n in enumerate(names)}
    ok = [name2i[g] for g in genes if g in name2i]
    sub = Xn[:, ok].toarray()
    return sub.mean(axis=1)


def is_mait_tcr(v, j, prod=None):
    v = str(v)
    j = str(j)
    okv = "TRAV1-2" in v or "TCRAV1-2" in v
    okj = j in MAIT_J or any(j.endswith(x) for x in MAIT_J)
    if prod is not None:
        p = str(prod).lower()
        if p in ("false", "0", "nan", "none"):
            return False
    return okv and okj


# ---------------- PART A: GSE164522 VDJ + metadata ----------------
def part_a():
    log("\n=== PART A: GSE164522 VDJ / metadata ===")
    vdj_p = os.path.join(BASE, r"GSE164522\GSE164522_vdj_final.csv.gz")
    meta_p = os.path.join(BASE, r"GSE164522\GSE164522_CRLM_metadata.csv.gz")
    if not os.path.exists(vdj_p):
        log("SKIP: vdj missing")
        return
    vdj = pd.read_csv(vdj_p, compression="gzip", low_memory=False)
    log("VDJ shape=%s cols=%s" % (vdj.shape, list(vdj.columns)[:30]))
    log(vdj.head(3).to_string())
    vcols = {c.lower(): c for c in vdj.columns}
    vcol = next((c for k, c in vcols.items() if "v_gene" in k or k == "v" or "trav" in k), None)
    jcol = next((c for k, c in vcols.items() if "j_gene" in k or k == "j" or "traj" in k), None)
    pcol = next((c for k, c in vcols.items() if "productive" in k), None)
    log("vdj gene cols: v=%s j=%s productive=%s" % (vcol, jcol, pcol))
    if vcol and jcol:
        vdj["mait"] = [is_mait_tcr(v, j, vdj[pcol].iloc[i] if pcol else None)
                       for i, (v, j) in enumerate(zip(vdj[vcol], vdj[jcol]))]
        tcol = next((c for k, c in vcols.items() if "tissue" in k or "sample" in k or "source" in k), None)
        if tcol:
            tab = vdj.groupby(tcol).agg(n_tcr=("mait", "size"), n_mait=("mait", "sum")).reset_index()
            tab["pct_mait"] = (100 * tab["n_mait"] / tab["n_tcr"]).round(3)
            tab = tab.sort_values("pct_mait", ascending=False)
            log("\nMAIT TCR by tissue/sample:\n" + tab.to_string(index=False))
            tab.to_csv(os.path.join(OUT, "gse164522_mait_by_tissue.csv"), index=False)
        else:
            log("MAIT TCR total: %d / %d" % (vdj["mait"].sum(), len(vdj)))
        vdj[vdj["mait"]].to_csv(os.path.join(OUT, "gse164522_mait_tcr.csv"), index=False)
    if os.path.exists(meta_p):
        meta = pd.read_csv(meta_p, compression="gzip", low_memory=False)
        log("meta shape=%s cols=%s" % (meta.shape, list(meta.columns)[:30]))
        log(meta.head(3).to_string())
        mcols = {c.lower(): c for c in meta.columns}
        tcol = next((c for k, c in mcols.items() if "tissue" in k or "source" in k or "sample_type" in k), None)
        ccol = next((c for k, c in mcols.items() if "celltype" in k or "cell_type" in k or "annotation" in k or "cluster" in k), None)
        if ccol:
            log("\nCell type counts:\n" + meta[ccol].value_counts().head(30).to_string())
            if tcol:
                ct = pd.crosstab(meta[tcol], meta[ccol])
                ct.to_csv(os.path.join(OUT, "gse164522_celltype_by_tissue.csv"))
                log("\nCell type by tissue (top cols):\n" + ct.iloc[:, :12].to_string())


# ---------------- PART B: GSE280312 DTCs VDJ + expression ----------------
def part_b():
    log("\n=== PART B: GSE280312 DTCs (VDJ + Flex expression) ===")
    d = os.path.join(BASE, "GSE280312")
    tar = os.path.join(d, "GSE280312_RAW.tar")
    if not os.path.exists(tar):
        log("SKIP: RAW.tar missing")
        return None
    import tarfile
    with tarfile.open(tar) as tf:
        tf.extractall(d)
    rows = []
    rep_scores = {}
    for vdjf in sorted(glob.glob(os.path.join(d, "*vdj_t_filtered_contig_annotations.csv.gz"))):
        rep = os.path.basename(vdjf).split("_")[1] + "_" + os.path.basename(vdjf).split("_")[2]
        v = pd.read_csv(vdjf, compression="gzip")
        if "productive" in v.columns:
            v = v[v["productive"].astype(str).str.lower().isin(["true", "1"])]
        tra = v[v["chain"] == "TRA"] if "chain" in v.columns else v
        tra = tra.copy()
        tra["mait"] = [is_mait_tcr(x, y) for x, y in zip(tra["v_gene"], tra["j_gene"])]
        if "cdr3" in tra.columns:
            tra["mait_strict"] = tra["mait"] & tra["cdr3"].astype(str).str.contains("DSNYQLI", case=False, na=False)
        else:
            tra["mait_strict"] = tra["mait"]
        mait_bc = set(x.split("-")[0] for x in tra.loc[tra["mait"], "barcode"].astype(str))
        mait_strict_bc = set(x.split("-")[0] for x in tra.loc[tra["mait_strict"], "barcode"].astype(str))
        # T cells: any barcode with TRA or TRB productive contig
        t_bc = set(x.split("-")[0] for x in v["barcode"].astype(str))
        rows.append({"rep": rep, "n_contig": len(v), "n_tcell": len(t_bc),
                     "n_mait_bc": len(mait_bc), "pct_mait_of_t": round(100 * len(mait_bc) / max(len(t_bc), 1), 3),
                     "n_mait_strict_bc": len(mait_strict_bc),
                     "pct_mait_strict_of_t": round(100 * len(mait_strict_bc) / max(len(t_bc), 1), 3)})
        # match expression h5: GEX GSM precedes VDJ GSM by 1
        gsm_vdj = os.path.basename(vdjf).split("_")[0]
        num = int(gsm_vdj[3:])
        h5f = glob.glob(os.path.join(d, "GSM%d_*count_filtered_feature_bc_matrix.h5" % (num - 1)))
        if not h5f:
            log("no h5 for %s (expected GSM%d)" % (rep, num - 1))
            continue
        X, names, bcs, ftype = read_10x_h5(h5f[0])
        Xn = cp10k_log(X)
        bc_str = [b.split("-")[0] for b in bcs]
        is_mait = np.array([b in mait_strict_bc for b in bc_str])
        is_t = np.array([b in t_bc for b in bc_str])
        core = gene_score(Xn, names, CORE)
        eff = gene_score(Xn, names, EFFECTOR)
        tsc = gene_score(Xn, names, TCORE)
        exc = gene_score(Xn, names, EXCLUDE)
        other_t = is_t & (~is_mait)
        if is_mait.sum() >= 3 and other_t.sum() >= 10:
            auc_core = roc_auc_score(is_mait[is_t], core[is_t])
            u = mannwhitneyu(core[is_mait], core[other_t], alternative="greater")
            rows[-1].update({"auc_core": round(auc_core, 3), "p_core": float(u.pvalue)})
            rep_scores[rep] = {
                "core_mait": float(core[is_mait].mean()), "core_other_t": float(core[other_t].mean()),
                "eff_mait": float(eff[is_mait].mean()), "eff_other_t": float(eff[other_t].mean()),
                "tcore_mait": float(tsc[is_mait].mean()), "tcore_other_t": float(tsc[other_t].mean()),
                "exclude_mait": float(exc[is_mait].mean()), "exclude_other_t": float(exc[other_t].mean()),
                "auc_core": round(auc_core, 3), "p_core": float(u.pvalue),
                "n_mait_cells": int(is_mait.sum()), "n_other_t": int(other_t.sum()),
            }
        else:
            log("%s: too few MAIT cells (%d)" % (rep, is_mait.sum()))
    tab = pd.DataFrame(rows)
    log("\nGSE280312 summary:\n" + tab.to_string(index=False))
    tab.to_csv(os.path.join(OUT, "gse280312_summary.csv"), index=False)
    if rep_scores:
        sd = pd.DataFrame(rep_scores).T
        log("\nMAIT vs other T signature means:\n" + sd.to_string())
        sd.to_csv(os.path.join(OUT, "gse280312_signature_compare.csv"))
    return rep_scores


# ---------------- PART C: GSE280313 Visium spatial ----------------
def part_c():
    log("\n=== PART C: GSE280313 Visium spatial ===")
    d = os.path.join(BASE, "GSE280313")
    h5s = sorted(glob.glob(os.path.join(d, "*filtered_feature_bc_matrix.h5")))
    if not h5s:
        log("SKIP: no Visium h5")
        return
    res = []
    for h5f in h5s:
        name = os.path.basename(h5f).split("_")[1]
        posf = glob.glob(os.path.join(d, "*%s_tissue_positions.csv.gz" % name))
        X, names, bcs, ftype = read_10x_h5(h5f)
        Xn = cp10k_log(X)
        core = gene_score(Xn, names, CORE)
        eff = gene_score(Xn, names, EFFECTOR)
        tsc = gene_score(Xn, names, TCORE)
        log("\n%s: spots=%d core mean=%.4f p95=%.4f tcore mean=%.4f" %
            (name, X.shape[0], core.mean(), np.percentile(core, 95), tsc.mean()))
        res.append({"sample": name, "spots": X.shape[0],
                    "core_mean": core.mean(), "core_p95": np.percentile(core, 95),
                    "core_p99": np.percentile(core, 99), "tcore_mean": tsc.mean(),
                    "eff_mean": eff.mean()})
        if posf:
            pos = pd.read_csv(posf[0], compression="gzip")
            if "barcode" not in pos.columns:
                pos = pd.read_csv(posf[0], compression="gzip", header=None)
                pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
            pos = pos[pos["in_tissue"] == 1].reset_index(drop=True)
            bmap = {b: i for i, b in enumerate(bcs)}
            idx = np.array([bmap.get(b, -1) for b in pos["barcode"]], dtype=int)
            ok = idx >= 0
            pos = pos[ok].copy()
            pos["core"] = core[idx[ok]]
            pos["tcore"] = tsc[idx[ok]]
            pos["eff"] = eff[idx[ok]]
            pos.to_csv(os.path.join(OUT, "gse280313_%s_spots.csv" % name), index=False)
            cx = "pxl_col_in_fullres" if "pxl_col_in_fullres" in pos.columns else "pxl_col"
            cy = "pxl_row_in_fullres" if "pxl_row_in_fullres" in pos.columns else "pxl_row"
            fig, ax = plt.subplots(figsize=(5, 5))
            sc = ax.scatter(pos[cx], -pos[cy], c=pos["core"], s=2,
                            cmap="magma", vmin=0, vmax=max(np.percentile(pos["core"], 98), 0.1))
            plt.colorbar(sc, ax=ax, label="MAIT core score")
            ax.set_title("%s Visium MAIT core" % name)
            ax.axis("off")
            plt.tight_layout()
            plt.savefig(os.path.join(OUT, "gse280313_%s_core.png" % name), dpi=130)
            plt.close()
    r = pd.DataFrame(res)
    log("\nVisium summary:\n" + r.to_string(index=False))
    r.to_csv(os.path.join(OUT, "gse280313_summary.csv"), index=False)


if __name__ == "__main__":
    log("=== MAIT pilot analysis start ===")
    part_a()
    part_b()
    part_c()
    log("=== DONE ===")
