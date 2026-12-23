# -*- coding: utf-8 -*-
"""Prepare RCTD / UCASpatial inputs: TCR-anchored reference + Visium V2 + Visium HD 32um."""
import os, glob, re
import numpy as np, pandas as pd, h5py
import scipy.sparse as sp
from scipy.io import mmwrite

BASE = os.environ.get("MAIT_DATA_ROOT", "data")
OUT = os.path.join(BASE, "deconv")
os.makedirs(OUT, exist_ok=True)
MAIT_J = {"TRAJ33", "TRAJ12", "TRAJ20"}


def log(m):
    print(m, flush=True)


def read_10x_h5(path):
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        bcs = np.array([x.decode() if isinstance(x, bytes) else x for x in g["barcodes"][:]])
        feats = g["features"]
        names = np.array([x.decode() if isinstance(x, bytes) else x for x in feats["name"][:]])
        X = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=g["shape"][:])
    return X.T.tocsr(), names, bcs  # cells x genes


def is_mait(v, j, cdr3):
    okv = "TRAV1-2" in str(v)
    okj = str(j) in MAIT_J
    okc = "DSNYQLI" in str(cdr3)
    return okv and okj and okc


def write_mtx(path, X):
    # Matrix::readMM expects genes x cells/spots
    mmwrite(path, X.T.tocoo(), field="integer")


# ---------------- 1. Reference from GSE280312 ----------------
def build_ref():
    d = os.path.join(BASE, "GSE280312")
    vdjs = sorted(glob.glob(os.path.join(d, "*vdj_t_filtered_contig_annotations.csv.gz")))
    Xs, metas = [], []
    genes_ref = None
    for vdjf in vdjs:
        v = pd.read_csv(vdjf, compression="gzip")
        rep = "_".join(os.path.basename(vdjf).split("_")[1:3])
        v = v[v["productive"].astype(str).str.lower().isin(["true", "1"])]
        tra = v[v["chain"] == "TRA"].copy()
        tra["mait"] = [is_mait(a, b, c) for a, b, c in zip(tra["v_gene"], tra["j_gene"], tra["cdr3"])]
        mait_bc = set(str(x).split("-")[0] for x in tra.loc[tra["mait"], "barcode"])
        t_bc = set(str(x).split("-")[0] for x in v["barcode"])
        gex_gsm = int(os.path.basename(vdjf).split("_")[0][3:]) - 1
        h5f = glob.glob(os.path.join(d, "GSM%d_*count_filtered_feature_bc_matrix.h5" % gex_gsm))
        if not h5f:
            log("MISS h5 for " + rep)
            continue
        X, names, bcs = read_10x_h5(h5f[0])
        if genes_ref is None:
            genes_ref = names
        else:
            assert np.array_equal(genes_ref, names)
        b16 = np.array([b.split("-")[0] for b in bcs])
        mait = np.isin(b16, list(mait_bc))
        tcell = np.isin(b16, list(t_bc))
        tot = np.asarray(X.sum(axis=1)).ravel()
        gi = {g: i for i, g in enumerate(names)}
        cd3 = np.asarray(X[:, [gi[g] for g in ["CD3D", "CD3E", "CD3G", "TRAC"] if g in gi]].sum(axis=1)).ravel()
        nk = np.asarray(X[:, [gi[g] for g in ["NKG7", "GNLY", "KLRD1"] if g in gi]].sum(axis=1)).ravel()
        mye = np.asarray(X[:, [gi[g] for g in ["LYZ", "CD68", "CD14", "AIF1"] if g in gi]].sum(axis=1)).ravel()
        lab = np.full(len(b16), "other", dtype=object)
        lab[mait] = "MAIT"
        lab[tcell & (~mait)] = "other_T"
        # non-T compartments, conservative marker thresholds
        lab[(~tcell) & (tot >= 300) & (cd3 <= 2) & (nk >= 10)] = "NK"
        lab[(~tcell) & (tot >= 300) & (cd3 <= 2) & (mye >= 10)] = "Myeloid"
        keep = lab != "other"
        Xs.append(X[keep])
        metas.append(pd.DataFrame({"barcode": b16[keep], "rep": rep, "label": lab[keep],
                                   "umi": tot[keep], "split": "train" if rep != "DTCs_Rep8" else "test"}))
        log("REF %s: cells=%d kept=%d MAIT=%d other_T=%d NK=%d Mye=%d" % (
            rep, len(b16), keep.sum(), (lab == "MAIT").sum(), (lab == "other_T").sum(),
            (lab == "NK").sum(), (lab == "Myeloid").sum()))
    X = sp.vstack(Xs).tocsr()
    meta = pd.concat(metas, ignore_index=True)
    # gene filter: detected in >= 5 cells
    det = np.asarray((X > 0).sum(axis=0)).ravel()
    gkeep = np.where(det >= 5)[0]
    X = X[:, gkeep].tocsr()
    genes = genes_ref[gkeep]
    write_mtx(os.path.join(OUT, "ref_counts.mtx"), X)
    pd.Series(genes).to_csv(os.path.join(OUT, "genes.txt"), index=False, header=False)
    meta.to_csv(os.path.join(OUT, "ref_meta.csv"), index=False)
    log("REF TOTAL: %d cells x %d genes; labels=%s" % (X.shape[0], X.shape[1], meta["label"].value_counts().to_dict()))
    # Train-only reference (Rep1-6+Rep8 excluded) for positive control
    tr = (meta["split"] == "train").values
    write_mtx(os.path.join(OUT, "ref_train_counts.mtx"), X[tr])
    meta[tr].to_csv(os.path.join(OUT, "ref_train_meta.csv"), index=False)
    # Held-out test cells for in-silico pseudo-spots
    te = (meta["split"] == "test").values
    write_mtx(os.path.join(OUT, "ref_test_counts.mtx"), X[te])
    meta[te].to_csv(os.path.join(OUT, "ref_test_meta.csv"), index=False)
    return genes, X, meta


# ---------------- 2. Visium V2 ----------------
def build_v2(genes):
    d = os.path.join(BASE, "GSE280313")
    gmap = {g: i for i, g in enumerate(genes)}
    mats, metas = [], []
    for h5f in sorted(glob.glob(os.path.join(d, "*filtered_feature_bc_matrix.h5"))):
        name = os.path.basename(h5f).split("_")[1]
        X, names, bcs = read_10x_h5(h5f)
        posf = glob.glob(os.path.join(d, "*%s_tissue_positions.csv.gz" % name))[0]
        pos = pd.read_csv(posf)
        pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
        pos = pos[pos["in_tissue"] == 1].set_index("barcode")
        common = pd.Index(bcs).intersection(pos.index)
        ii = pd.Index(bcs).get_indexer(common)
        Xs = X[ii]
        # align to reference gene list via single column permutation
        idx_src = [j for j, g in enumerate(names) if g in gmap]
        idx_dst = [gmap[names[j]] for j in idx_src]
        Z = sp.csr_matrix((Xs.shape[0], len(genes)), dtype=np.float64)
        Z[:, idx_dst] = Xs[:, idx_src]
        tot = np.asarray(Z.sum(axis=1)).ravel()
        m = pd.DataFrame({"barcode": common, "sample": name, "umi": tot,
                          "array_row": pos.loc[common, "array_row"].values,
                          "array_col": pos.loc[common, "array_col"].values,
                          "pxl_row": pos.loc[common, "pxl_row"].values,
                          "pxl_col": pos.loc[common, "pxl_col"].values})
        keep_mask = (tot >= 50)
        m = m[keep_mask].reset_index(drop=True)
        Z = Z[keep_mask]
        mats.append(Z)
        metas.append(m)
        log("V2 %s: in_tissue=%d umi>=50=%d median_umi=%.0f" % (name, len(ii), len(m), np.median(m["umi"])))
    Z = sp.vstack(mats).tocsr()
    meta = pd.concat(metas, ignore_index=True)
    write_mtx(os.path.join(OUT, "v2_counts.mtx"), Z)
    meta.to_csv(os.path.join(OUT, "v2_meta.csv"), index=False)
    log("V2 TOTAL: %d spots x %d genes" % (Z.shape[0], Z.shape[1]))


# ---------------- 3. Visium HD 32um ----------------
def build_hd(genes):
    d = os.path.join(BASE, "GSE280315")
    gmap = {g: i for i, g in enumerate(genes)}
    pat = re.compile(r"^s_(\d{3})um_(\d+)_(\d+)(?:-\d+)?$")
    mats, metas = [], []
    for h5f in sorted(glob.glob(os.path.join(d, "*filtered_feature_bc_matrix.h5"))):
        name = os.path.basename(h5f).split("_")[1]
        with h5py.File(h5f, "r") as f:
            g = f["matrix"]
            bcs = np.array([x.decode() if isinstance(x, bytes) else x for x in g["barcodes"][:]])
            names = np.array([x.decode() if isinstance(x, bytes) else x for x in g["features"]["name"][:]])
            X = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=g["shape"][:]).T.tocsr()
        # 4x4 grid aggregation -> 32um meta-bin
        rows, cols = [], []
        for b in bcs:
            m = pat.match(b)
            if m:
                rows.append(int(m.group(2)) // 4)
                cols.append(int(m.group(3)) // 4)
            else:
                rows.append(-1); cols.append(-1)
        r = np.array(rows, dtype=np.int64)
        c = np.array(cols, dtype=np.int64)
        ok = r >= 0
        r, c, bsel = r[ok], c[ok], np.where(ok)[0]
        rr, cc = r // 4, c // 4
        keys = rr * 100000 + cc
        uk, inv = np.unique(keys, return_inverse=True)
        A = sp.csr_matrix((np.ones(len(inv)), (inv, bsel)), shape=(len(uk), len(bcs)))
        src_names = [g for g in names if g in gmap]
        src = [np.where(names == g)[0][0] for g in src_names]
        dst = [gmap[g] for g in src_names]
        Z = sp.csr_matrix((len(uk), len(genes)), dtype=np.float64)
        Z[:, dst] = A @ X[:, src]
        tot = np.asarray(Z.sum(axis=1)).ravel()
        nb8 = np.asarray(A.sum(axis=1)).ravel()
        m = pd.DataFrame({"sample": name, "r32": uk // 100000, "c32": uk % 100000,
                          "umi": tot, "n_bin8": nb8})
        # filter by UMI to keep RCTD tractable
        keep = (m["umi"] >= 100).values
        Z = Z[keep]
        m = m[keep].reset_index(drop=True)
        mats.append(Z)
        metas.append(m)
        log("HD32 %s: 32um bins=%d umi>=100=%d median_umi=%.0f" % (name, len(uk), len(m), np.median(m["umi"])))
    Z = sp.vstack(mats).tocsr()
    meta = pd.concat(metas, ignore_index=True)
    write_mtx(os.path.join(OUT, "hd32_counts.mtx"), Z)
    meta.to_csv(os.path.join(OUT, "hd32_meta.csv"), index=False)
    log("HD32 TOTAL: %d bins x %d genes" % (Z.shape[0], Z.shape[1]))


if __name__ == "__main__":
    genes, X, meta = build_ref()
    build_v2(genes)
    build_hd(genes)
