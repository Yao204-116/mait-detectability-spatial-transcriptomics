# -*- coding: utf-8 -*-
"""Summarize RCTD + UCASpatial-style deconvolution rescue experiment."""
import os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = r"data\results"
HEX = [(0, 1), (1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1)]


def morans_i(vals, coords, neigh):
    v = np.asarray(vals, float)
    mu = v.mean()
    den = ((v - mu) ** 2).sum()
    if den == 0: return np.nan
    pos = {(int(r), int(c)): i for i, (r, c) in enumerate(coords)}
    num = 0.0; m = 0
    for (r, c), i in pos.items():
        for dr, dc in neigh:
            j = pos.get((r + dr, c + dc))
            if j is not None:
                num += (v[i] - mu) * (v[j] - mu); m += 1
    return (len(v) / max(m, 1)) * num / den


rows = []
for tag, meth, coord in [
    ("v2", "RCTD", ("array_row", "array_col")),
    ("v2", "UCASP", ("array_row", "array_col")),
    ("hd32", "RCTD", ("r32", "c32")),
    ("hd32", "UCASP", ("r32", "c32")),
]:
    fn = "deconv_%s_%s.csv" % (tag, "rctd_weights" if meth == "RCTD" else "ucasp_props")
    d = pd.read_csv(os.path.join(OUT, fn))
    neigh = HEX if tag == "v2" else [(0, 1), (1, 0), (0, -1), (-1, 0),
                                     (1, 1), (1, -1), (-1, 1), (-1, -1)]
    for s in sorted(d["sample"].unique()):
        sub = d[d["sample"] == s].reset_index(drop=True)
        crd = list(zip(sub[coord[0]].astype(int), sub[coord[1]].astype(int)))
        rows.append({
            "platform": "Visium V2" if tag == "v2" else "Visium HD 32um",
            "method": meth, "sample": s, "n": len(sub),
            "MAIT_mean": round(sub["MAIT"].mean(), 5),
            "MAIT_sd": round(sub["MAIT"].std(), 5),
            "MAIT_p95": round(sub["MAIT"].quantile(.95), 5),
            "pct_gt_0.01": round((sub["MAIT"] > .01).mean(), 3),
            "pct_gt_0.05": round((sub["MAIT"] > .05).mean(), 3),
            "MoranI_MAIT": round(morans_i(sub["MAIT"], crd, neigh), 4),
        })
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "deconv_rescue_summary.csv"), index=False)
print(tab.to_string(index=False))

# Positive control
pc = []
for meth, fn in [("RCTD", "deconv_posctrl_rctd_weights.csv"),
                 ("UCASP", "deconv_posctrl_ucasp_props.csv")]:
    d = pd.read_csv(os.path.join(OUT, fn))
    for f in sorted(d["target_frac"].unique()):
        s = d[d["target_frac"] == f]
        pc.append({"method": meth, "target_frac": f, "n": len(s),
                   "mean_est": round(s["MAIT"].mean(), 4),
                   "sd": round(s["MAIT"].std(), 4),
                   "bias": round(s["MAIT"].mean() - f, 4),
                   "detect_gt_0.01": round((s["MAIT"] > .01).mean(), 3)})
pctab = pd.DataFrame(pc)
pctab.to_csv(os.path.join(OUT, "deconv_posctrl_summary.csv"), index=False)
print("\nPOSITIVE CONTROL\n" + pctab.to_string(index=False))

# Figure
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for meth, col in [("RCTD", "#C0392B"), ("UCASP", "#2C3E50")]:
    sub = pctab[pctab["method"] == meth]
    ax[0].plot(sub["target_frac"] * 100, sub["mean_est"] * 100, "o-", color=col,
               label="%s (bias %+.1f%%~%+.1f%%)" % (meth, 100 * sub["bias"].min(), 100 * sub["bias"].max()))
ax[0].plot([0, 12], [0, 12], "k--", lw=1, alpha=.6, label="ground truth")
ax[0].set_xlabel("True MAIT fraction in pseudo-spots (%)")
ax[0].set_ylabel("Estimated MAIT fraction (%)")
ax[0].set_title("A. Positive control (in-silico pseudo-spots)")
ax[0].legend(fontsize=8); ax[0].grid(alpha=.25)

x = np.arange(4)
labs = ["V2\nP2CRC", "V2\nP3NAT", "HD32\nP1CRC", "HD32\nP3NAT"]
r = tab[tab["method"] == "RCTD"].set_index(["platform", "sample"])
u = tab[tab["method"] == "UCASP"].set_index(["platform", "sample"])
keys = [("Visium V2", "P2CRC"), ("Visium V2", "P3NAT"),
        ("Visium HD 32um", "P1CRC"), ("Visium HD 32um", "P3NAT")]
vals_r = [r.loc[k, "MAIT_mean"] for k in keys]
vals_u = [u.loc[k, "MAIT_mean"] for k in keys]
w = .35
ax[1].bar(x - w/2, [v * 100 for v in vals_r], w, color="#C0392B", label="RCTD")
ax[1].bar(x + w/2, [v * 100 for v in vals_u], w, color="#2C3E50", label="UCASP-style WNNLS")
ax[1].set_xticks(x); ax[1].set_xticklabels(labs, fontsize=8)
ax[1].set_ylabel("Estimated MAIT fraction (%)")
ax[1].set_title("B. Real tissue: tumour vs normal adjacent")
ax[1].legend(fontsize=8); ax[1].grid(axis="y", alpha=.25)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "deconv_rescue_figure.png"), dpi=160)
plt.close()
print("Wrote deconv_rescue_summary.csv, deconv_posctrl_summary.csv, deconv_rescue_figure.png")
