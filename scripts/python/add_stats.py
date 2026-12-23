# -*- coding: utf-8 -*-
"""补算统计三件套：AUC bootstrap 95% CI / Moran's I 999-permutation test / BH FDR."""
import os, re, glob, gzip, sys
import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp
from scipy.stats import rankdata, fisher_exact
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze as A

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "results")
B_BOOT = 2000
B_PERM = 999
SEED = 42
HEX = ((0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1))
NEI8 = ((0, 1), (0, -1), (1, 0), (-1, 0), (1, 1), (1, -1), (-1, 1), (-1, -1))


def log(m):
    print(m, flush=True)


def bh_fdr(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        k = n - rank
        prev = min(prev, p[i] * n / k)
        q[i] = prev
    return q


def auc_fast(a, o):
    """Rank-based AUC (equivalent to ROC AUC / Mann-Whitney U)."""
    allv = np.concatenate([a, o])
    r = rankdata(allv)
    na = len(a)
    return (r[:na].sum() - na * (na + 1) / 2.0) / (na * len(o))


def morans_i(vals, r, c, offsets):
    v = np.asarray(vals, dtype=float)
    v = v - v.mean()
    den = (v ** 2).sum()
    if den <= 0:
        return np.nan
    pos = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(r, c))}
    num, pairs = 0.0, 0
    for i, (a, b) in enumerate(zip(r, c)):
        for dr, dc in offsets:
            j = pos.get((int(a) + dr, int(b) + dc))
            if j is not None:
                num += v[i] * v[j]
                pairs += 1
    return (len(v) / max(pairs, 1)) * num / den


def perm_test(vals, r, c, offsets, B=B_PERM, seed=SEED):
    obs = morans_i(vals, r, c, offsets)
    rng = np.random.default_rng(seed)
    v = np.asarray(vals, dtype=float)
    perm = np.empty(B)
    for b in range(B):
        perm[b] = morans_i(rng.permutation(v), r, c, offsets)
    p_greater = (1 + np.sum(perm >= obs)) / (B + 1)
    p_less = (1 + np.sum(perm <= obs)) / (B + 1)
    p_two = min(1.0, 2 * min(p_greater, p_less))
    return obs, float(np.mean(perm)), float(np.std(perm)), float(p_greater), float(p_less), float(p_two)


# ---------- 1. AUC bootstrap CI (GSE280312) ----------
def auc_ci():
    log("=== 1. AUC bootstrap CI (GSE280312) ===")
    d = os.path.join(BASE, "GSE280312")
    rng = np.random.default_rng(SEED)
    rows = []
    for vdjf in sorted(glob.glob(os.path.join(d, "*vdj_t_filtered_contig_annotations.csv.gz"))):
        rep = "_".join(os.path.basename(vdjf).split("_")[1:3])
        v = pd.read_csv(vdjf, compression="gzip")
        if "productive" in v.columns:
            v = v[v["productive"].astype(str).str.lower().isin(["true", "1"])]
        tra = v[v["chain"] == "TRA"].copy() if "chain" in v.columns else v.copy()
        tra["mait"] = [A.is_mait_tcr(x, y) for x, y in zip(tra["v_gene"], tra["j_gene"])]
        tra["mait_strict"] = tra["mait"] & tra["cdr3"].astype(str).str.contains("DSNYQLI", case=False, na=False)
        mait_bc = set(x.split("-")[0] for x in tra.loc[tra["mait_strict"], "barcode"].astype(str))
        t_bc = set(x.split("-")[0] for x in v["barcode"].astype(str))
        num = int(os.path.basename(vdjf).split("_")[0][3:])
        h5f = glob.glob(os.path.join(d, "GSM%d_*count_filtered_feature_bc_matrix.h5" % (num - 1)))[0]
        X, names, bcs, _ = A.read_10x_h5(h5f)
        Xn = A.cp10k_log(X)
        core = A.gene_score(Xn, names, A.CORE)
        is_mait = np.array([b.split("-")[0] in mait_bc for b in bcs])
        is_t = np.array([b.split("-")[0] in t_bc for b in bcs])
        a = core[is_mait]
        o = core[is_t & ~is_mait]
        obs = roc_auc_score(np.r_[np.ones(len(a)), np.zeros(len(o))], np.r_[a, o])
        boot = np.empty(B_BOOT)
        for b in range(B_BOOT):
            ab = rng.choice(a, size=len(a), replace=True)
            ob = rng.choice(o, size=len(o), replace=True)
            boot[b] = auc_fast(ab, ob)
        lo, hi = np.percentile(boot, [2.5, 97.5])
        rows.append({"rep": rep, "n_mait": len(a), "n_other_t": len(o),
                     "auc": round(obs, 4), "auc_ci95_lo": round(lo, 4), "auc_ci95_hi": round(hi, 4),
                     "p_mwu_onesided": float(A.mannwhitneyu(a, o, alternative="greater").pvalue),
                     "B": B_BOOT})
        log("%s AUC=%.4f CI=[%.4f, %.4f]" % (rep, obs, lo, hi))
    tab = pd.DataFrame(rows)
    tab["q_bh"] = bh_fdr(tab["p_mwu_onesided"].values)
    tab.to_csv(os.path.join(OUT, "gse280312_auc_ci.csv"), index=False)
    # across-replicate mean AUC bootstrap CI
    rng2 = np.random.default_rng(SEED)
    means = np.array([np.mean(rng2.choice(tab["auc"].values, size=len(tab), replace=True)) for _ in range(B_BOOT)])
    mlo, mhi = np.percentile(means, [2.5, 97.5])
    log("MEAN AUC = %.4f  bootstrap CI95 = [%.4f, %.4f]  SD=%.4f" %
        (tab["auc"].mean(), mlo, mhi, tab["auc"].std()))
    return tab, (tab["auc"].mean(), mlo, mhi, tab["auc"].std())


# ---------- 2. Moran's I permutation tests ----------
def moran_perm():
    log("\n=== 2. Moran's I 999-permutation tests ===")
    rows = []
    # V2 (GSE280313): recompute core_t_z exactly as in part_c_spatial.py
    d2 = os.path.join(BASE, "GSE280313")
    for name in ["P2CRC", "P3NAT", "P5NAT"]:
        h5f = glob.glob(os.path.join(d2, "*%s_filtered_feature_bc_matrix.h5" % name))[0]
        posf = glob.glob(os.path.join(d2, "*%s_tissue_positions.csv.gz" % name))[0]
        X, gnames, bcs, _ = A.read_10x_h5(h5f)
        Xn = A.cp10k_log(X)
        pos = pd.read_csv(posf, compression="gzip")
        pos = pos[pos["in_tissue"] == 1].reset_index(drop=True)
        bmap = {b: i for i, b in enumerate(bcs)}
        idx = np.array([bmap.get(b, -1) for b in pos["barcode"]], dtype=int)
        ok = idx >= 0
        pos = pos[ok].reset_index(drop=True)
        Xn = Xn[idx[ok]]
        core = A.gene_score(Xn, gnames, A.CORE)
        tcore = A.gene_score(Xn, gnames, A.TCORE)
        core_t = A.gene_score(Xn, gnames, [g for g in A.CORE if g != "SLC4A10"])
        tmask = tcore >= np.percentile(tcore, 75)
        ctz = np.zeros(len(pos))
        z = (core_t[tmask] - core_t[tmask].mean()) / max(core_t[tmask].std(), 1e-9)
        ctz[tmask] = z
        r, c = pos["array_row"].values, pos["array_col"].values
        for label, vals in [("core7_allspots", core), ("coreT_z_top25pct", ctz)]:
            obs, pmean, psd, pg, pl, p2 = perm_test(vals, r, c, HEX)
            rows.append({"platform": "Visium V2", "sample": name, "metric": label,
                         "neighbour": "hex6", "moranI": round(obs, 4),
                         "perm_mean": round(pmean, 4), "perm_sd": round(psd, 4),
                         "p_greater": round(pg, 4), "p_less": round(pl, 4), "p_two_sided": round(p2, 4),
                         "n": len(vals), "B": B_PERM})
            log("V2 %s %-18s I=%+.4f  p_greater=%.4f p_less=%.4f p_two=%.4f" %
                (name, label, obs, pg, pl, p2))
    tab2 = pd.DataFrame(rows)
    tab2["q_bh"] = bh_fdr(tab2["p_two_sided"].values)
    tab2.to_csv(os.path.join(OUT, "gse280313_moran_perm.csv"), index=False)

    # HD (GSE280315 clean T-bins)
    rows3 = []
    for name in ["P1CRC", "P3NAT"]:
        f = os.path.join(OUT, "gse280315_%s_tbins_clean.csv" % name)
        p = pd.read_csv(f)
        r, c = p["row"].values, p["col"].values
        for label, vals in [("core6_umi", p["core_umi"].values), ("core6_z", p["core_z"].values)]:
            obs, pmean, psd, pg, pl, p2 = perm_test(vals, r, c, NEI8)
            rows3.append({"sample": name, "metric": label, "neighbour": "rook+queen8",
                          "moranI": round(obs, 4), "perm_mean": round(pmean, 4),
                          "perm_sd": round(psd, 4), "p_greater": round(pg, 4),
                          "p_less": round(pl, 4), "p_two_sided": round(p2, 4),
                          "n": len(vals), "B": B_PERM})
            log("HD %s %-12s I=%+.4f  p_greater=%.4f p_less=%.4f p_two=%.4f" %
                (name, label, obs, pg, pl, p2))
    tab3 = pd.DataFrame(rows3)
    tab3["q_bh"] = bh_fdr(tab3["p_two_sided"].values)
    tab3.to_csv(os.path.join(OUT, "gse280315_hd_moran_perm.csv"), index=False)
    return tab2, tab3


# ---------- 3. BH FDR for gene-level Fisher tests ----------
def hd_load(name):
    d = os.path.join(BASE, "GSE280315")
    h5f = glob.glob(os.path.join(d, "*%s_filtered_feature_bc_matrix.h5" % name))[0]
    posf = glob.glob(os.path.join(d, "*%s_tissue_positions.parquet.gz" % name))[0]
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
    with gzip.open(posf, "rb") as f:
        pos = pd.read_parquet(f)
    bmap = {b: i for i, b in enumerate(bcs)}
    idx = np.array([bmap.get(b, -1) for b in pos["barcode"].astype(str)], dtype=int)
    ok = idx >= 0
    return X[idx[ok]], names


def gene_fdr():
    log("\n=== 3. BH FDR: gene-level Fisher exact tests (Visium HD) ===")
    genes = A.CORE[1:] + ["ZBTB16"]   # CORE6 + ZBTB16
    X1, names = hd_load("P1CRC")
    X2, _ = hd_load("P3NAT")
    d = {g: i for i, g in enumerate(names)}
    t7 = [d[g] for g in A.TCORE if g in d]
    cd3 = [d[g] for g in ["CD3D", "CD3E", "CD3G", "TRAC"] if g in d]
    # binomial thinning of P1CRC exactly as in part_d_hd_match.py (for exploratory family)
    tot1_raw = np.asarray(X1.sum(axis=1)).ravel()
    tot2_raw = np.asarray(X2.sum(axis=1)).ravel()
    p_thin = min(1.0, float(np.median(tot2_raw) / np.median(tot1_raw)))
    X1t = X1.copy()
    rng = np.random.default_rng(42)
    X1t.data = X1t.data * (rng.random(X1t.nnz) < p_thin)
    X1t.eliminate_zeros()
    log("binomial thinning p=%.5f (median P3NAT %.1f / P1CRC %.1f)" %
        (p_thin, np.median(tot2_raw), np.median(tot1_raw)))

    store = {}
    for label, X, Xexp in [("P1CRC", X1, X1t), ("P3NAT", X2, X2)]:
        tot = np.asarray(X.sum(axis=1)).ravel()
        tcore = np.asarray(X[:, t7].sum(axis=1)).ravel()
        n_cd3 = np.asarray((X[:, cd3] > 0).sum(axis=1)).ravel()
        # primary clean strict T-bin mask (part_d_hd_clean.py)
        win = (tot >= 50) & (tot <= 250)
        tbin = win & (n_cd3 >= 2) & (tcore >= 2)
        # exploratory UMI>=50 T-rich mask (part_d_hd_match.py t1/t2)
        tot_e = np.asarray(Xexp.sum(axis=1)).ravel()
        Xn_e = A.cp10k_log(Xexp)
        tcore_e = A.gene_score(Xn_e, names, A.TCORE)
        thr_e = np.percentile(tcore_e[tot_e >= 50], 75)
        t2 = (tot_e >= 50) & (tcore_e >= thr_e)
        store[label] = {"X": X, "Xexp": Xexp, "tbin_clean": tbin, "tbin_explor": t2,
                        "n_clean": int(tbin.sum()), "n_explor": int(t2.sum())}
        log("%s n_clean=%d n_explor=%d" % (label, int(tbin.sum()), int(t2.sum())))
    out = []
    for family, key in [("primary_clean_Tbins", "tbin_clean"),
                        ("exploratory_UMIge50_Trich", "tbin_explor")]:
        fam = []
        n1, n2 = store["P1CRC"]["n_" + key.split("_")[1]], store["P3NAT"]["n_" + key.split("_")[1]]
        xkey = "X" if family == "primary_clean_Tbins" else "Xexp"
        for g in genes:
            gi = d[g]
            k1 = int((np.asarray(store["P1CRC"][xkey][store["P1CRC"][key], gi].todense()).ravel() > 0).sum())
            k2 = int((np.asarray(store["P3NAT"][xkey][store["P3NAT"][key], gi].todense()).ravel() > 0).sum())
            orr, p = fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])
            fam.append({"family": family, "gene": g, "n_P1CRC": n1, "k_P1CRC": k1,
                        "pct_P1CRC": round(100 * k1 / max(n1, 1), 3),
                        "n_P3NAT": n2, "k_P3NAT": k2,
                        "pct_P3NAT": round(100 * k2 / max(n2, 1), 3),
                        "OR_P1CRC_vs_P3NAT": round(orr, 4) if np.isfinite(orr) else np.inf,
                        "p_fisher": float(p)})
        q = bh_fdr([r["p_fisher"] for r in fam])
        for r, qv in zip(fam, q):
            r["q_bh"] = float(qv)
        out += fam
        log("--- %s ---" % family)
        for r in fam:
            log("%-10s %6.2f%% vs %6.2f%%  OR=%.3f  p=%.4g  q=%.4g" %
                (r["gene"], r["pct_P1CRC"], r["pct_P3NAT"], r["OR_P1CRC_vs_P3NAT"], r["p_fisher"], r["q_bh"]))
    tab = pd.DataFrame(out)
    tab.to_csv(os.path.join(OUT, "gse280315_hd_gene_fdr.csv"), index=False)
    return tab


if __name__ == "__main__":
    t_auc, mean_ci = auc_ci()
    t_v2, t_hd = moran_perm()
    t_fdr = gene_fdr()
    with open(os.path.join(OUT, "stats_supplement.txt"), "w", encoding="utf-8") as f:
        f.write("AUC bootstrap 95%% CI (B=%d, seed=%d)\n" % (B_BOOT, SEED))
        f.write(t_auc.to_string(index=False) + "\n")
        f.write("Mean AUC=%.4f  CI95=[%.4f, %.4f]  SD=%.4f\n\n" % mean_ci)
        f.write("Moran's I permutation (B=%d, seed=%d) - Visium V2\n" % (B_PERM, SEED))
        f.write(t_v2.to_string(index=False) + "\n\n")
        f.write("Moran's I permutation (B=%d, seed=%d) - Visium HD\n" % (B_PERM, SEED))
        f.write(t_hd.to_string(index=False) + "\n\n")
        f.write("Gene-level Fisher exact + BH FDR - Visium HD\n")
        f.write(t_fdr.to_string(index=False) + "\n")
    log("\nALL DONE -> results/stats_supplement.txt")
