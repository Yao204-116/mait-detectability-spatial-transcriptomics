import h5py, glob, os, re
import numpy as np, pandas as pd
from scipy import sparse

D = r"data\GSE280312"
MARK = {
    "Epi": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDX1", "CDX2"],
    "Fibro": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRB"],
    "Myeloid": ["LYZ", "CD68", "CD14", "AIF1", "C1QA"],
    "B": ["MS4A1", "CD79A", "CD79B"],
    "NK": ["NKG7", "GNLY", "KLRD1", "NCAM1"],
    "T": ["CD3D", "CD3E", "CD3G", "TRAC"],
    "Endo": ["PECAM1", "VWF", "CLDN5"],
}
files = sorted(glob.glob(os.path.join(D, "*count_filtered_feature_bc_matrix.h5")))
print("n_h5", len(files))
for f in files[:2]:
    with h5py.File(f, "r") as h:
        m = h["matrix"]
        g = np.array([x.decode() if isinstance(x, bytes) else x for x in m["features"]["name"][:]])
        X = sparse.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:])
        X = X.T.tocsr()  # cells x genes
    tot = np.asarray(X.sum(axis=1)).ravel()
    print("\n", os.path.basename(f), "cells", X.shape[0], "median_umi", np.median(tot))
    gi = {k: np.array([np.where(g == s)[0][0] for s in v if s in set(g)]) for k, v in MARK.items()}
    for k, idx in gi.items():
        val = np.asarray(X[:, idx].sum(axis=1)).ravel()
        print("  %-8s detect>=3UMI: %5d (%5.1f%%)  meanUMI=%.1f" % (
            k, (val >= 3).sum(), 100 * (val >= 3).mean(), val.mean()))
