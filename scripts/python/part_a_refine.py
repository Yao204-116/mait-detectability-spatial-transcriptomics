# -*- coding: utf-8 -*-
"""Refined GSE164522 MAIT TCR analysis: cell-level, patient-level, and annotation cross-check."""
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.environ.get("MAIT_DATA_ROOT", "data")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)
VDJ = os.path.join(BASE, r"GSE164522\GSE164522_vdj_final.csv.gz")
META = os.path.join(BASE, r"GSE164522\GSE164522_CRLM_metadata.csv.gz")

TISSUE_NAME = {
    "PT": "primary tumor", "PN": "primary normal",
    "MT": "metastasis tumor", "MN": "metastasis normal",
    "MT1": "metastasis tumor (sub)", "MT2": "metastasis tumor (sub)",
    "MN1": "metastasis normal (sub)", "MN2": "metastasis normal (sub)",
    "LN": "lymph node", "PBMC": "PBMC",
}
MAIT_J = {"TRAJ33", "TRAJ12", "TRAJ20"}

v = pd.read_csv(VDJ, compression="gzip", low_memory=False)
m = pd.read_csv(META, compression="gzip", low_memory=False)

v["bc16"] = v["barcode"].astype(str).str.split("-").str[0]
m["bc16"] = m["Unnamed: 0"].astype(str).str.split("-").str[0]

# productive alpha chains only
prod = v["productive_a"].astype(str).str.lower().isin(["true", "1"])
va = v[prod & (v["chain_a"] == "TRA")].copy()
va["mait_tcr"] = va["v_gene_a"].astype(str).str.contains("TRAV1-2") & va["j_gene_a"].isin(MAIT_J)
va["canonical"] = va["cdr3_a"].astype(str).str.contains("DSNYQLI", case=False, na=False)
va["mait_strict"] = va["mait_tcr"] & va["canonical"]

# one row per cell barcode (take first productive TRA)
cell = va.drop_duplicates("bc16").copy()
cell["tissue"] = cell["TISSUE_a"].map(TISSUE_NAME).fillna(cell["TISSUE_a"])
cell["patient"] = cell["Patient_a"]

print("productive TRA cells:", len(cell))
print("TRAV1-2 + TRAJ33/12/20 cells:", int(cell["mait_tcr"].sum()))
print("  of which canonical CDR3 DSNYQLI:", int(cell["mait_strict"].sum()))
print("  non-canonical examples:")
print(cell.loc[cell["mait_tcr"] & ~cell["canonical"], ["v_gene_a", "j_gene_a", "cdr3_a"]].head(8).to_string(index=False))

# tissue-level table
def summarize(df, label, key):
    g = df.groupby(key).agg(n_tcell=(label, "size"), n_mait=(label, "sum")).reset_index()
    g["pct_mait"] = (100 * g["n_mait"] / g["n_tcell"]).round(2)
    return g.sort_values("pct_mait", ascending=False)

tab = summarize(cell, "mait_tcr", "tissue")
tab_strict = summarize(cell, "mait_strict", "tissue")
tab = tab.merge(tab_strict[["tissue", "n_mait", "pct_mait"]], on="tissue",
                suffixes=("", "_strict"))
tab.to_csv(os.path.join(OUT, "gse164522_mait_by_tissue_celllevel.csv"), index=False)
print("\n=== Cell-level MAIT TCR by tissue ===")
print(tab.to_string(index=False))

# patient-level for major tissues
pt = cell.groupby(["tissue", "patient"]).agg(n_tcell=("mait_tcr", "size"),
                                             n_mait=("mait_tcr", "sum")).reset_index()
pt["pct_mait"] = (100 * pt["n_mait"] / pt["n_tcell"]).round(2)
pt = pt[pt["n_tcell"] >= 50].sort_values(["tissue", "pct_mait"], ascending=[True, False])
pt.to_csv(os.path.join(OUT, "gse164522_mait_by_patient.csv"), index=False)
print("\n=== Patient-level (tissues with >=50 TCR+ cells) ===")
for t, sub in pt.groupby("tissue"):
    print("%-20s patients=%2d  median=%.2f%%  range=%.2f-%.2f%%" %
          (t, len(sub), sub["pct_mait"].median(), sub["pct_mait"].min(), sub["pct_mait"].max()))

# join to expression metadata annotations
ann = m[["bc16", "tissue", "patient", "celltype_global", "celltype_major", "celltype_sub", "louvain"]].drop_duplicates("bc16")
j = cell.merge(ann, on="bc16", how="left", suffixes=("_vdj", "_rna"))
print("\n=== VDJ-RNA barcode match rate: %.1f%% ===" % (100 * j["celltype_major"].notna().mean()))
ct = j[j["celltype_major"].notna()]
comp = ct.groupby("celltype_major").agg(n_tcr=("mait_tcr", "size"), n_mait=("mait_tcr", "sum")).reset_index()
comp["pct_of_mait"] = (100 * comp["n_mait"] / max(comp["n_mait"].sum(), 1)).round(1)
comp["pct_within_ct"] = (100 * comp["n_mait"] / comp["n_tcr"]).round(2)
comp = comp.sort_values("n_mait", ascending=False)
comp.to_csv(os.path.join(OUT, "gse164522_mait_annotation.csv"), index=False)
print("\n=== Annotation of MAIT TCR+ cells ===")
print(comp.to_string(index=False))

sub = ct.groupby("celltype_sub").agg(n_tcr=("mait_tcr", "size"), n_mait=("mait_tcr", "sum")).reset_index()
sub["pct_of_mait"] = (100 * sub["n_mait"] / max(sub["n_mait"].sum(), 1)).round(1)
sub = sub.sort_values("n_mait", ascending=False).head(20)
sub.to_csv(os.path.join(OUT, "gse164522_mait_subannotation.csv"), index=False)
print("\n=== Top MAIT TCR+ sub-clusters ===")
print(sub.to_string(index=False))

# figure
order = ["PBMC", "lymph node", "primary tumor", "primary normal", "metastasis tumor", "metastasis normal"]
p = tab.set_index("tissue").reindex(order).dropna()
fig, ax = plt.subplots(figsize=(7.2, 3.6))
x = np.arange(len(p))
ax.bar(x, p["pct_mait"], color="#C0392B", alpha=0.85, label="TRAV1-2 + TRAJ33/12/20")
ax.bar(x, p["pct_mait_strict"], color="#E67E22", alpha=0.9, width=0.55, label="+ canonical CDR3")
ax.set_xticks(x)
ax.set_xticklabels(p.index, rotation=25, ha="right", fontsize=9)
ax.set_ylabel("% of productive TRA+ cells")
ax.set_title("GSE164522: MAIT TCR+ cells across tissues (cell-level)")
ax.legend(fontsize=8)
ax.grid(axis="y", alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "gse164522_mait_by_tissue.png"), dpi=150)
plt.close()
print("\nSAVED figures/tables to", OUT)
