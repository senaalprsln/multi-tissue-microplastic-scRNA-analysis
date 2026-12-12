# -*- coding: utf-8 -*-
"""
Wilcoxon (cell-level) vs pseudobulk DESeq2 comparison, Myeloid_Macrophages, micro vs control.

Inputs (same single saved scVI run):
  processed/immune_cells_condition.h5ad  (obs: immune_celltype, tissue, condition_simple; raw counts in layers["counts"])
  gene lists from 14_enrichment_gene_lists.py (results/gene_lists/, one gene per line):
    pooled_up.txt, pooled_down.txt           -> pooled (kidney + lung) DESeq2 significant genes
    kidney_only_up.txt, kidney_only_down.txt -> kidney-only DESeq2 significant genes
    background.txt                           -> genes tested in DESeq2
Outputs (results/wilcoxon_vs_deseq2/):
  wilcoxon_macrophage_all.csv, comparison_summary.csv, wilcoxon_only_genes.csv, overlap.png
"""
import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt

H5AD = "processed/immune_cells_condition.h5ad"
CELLTYPE = "Myeloid_Macrophages"
PADJ = 0.05
MIN_CELLS = 10          # per group
OUT = "results/wilcoxon_vs_deseq2"
os.makedirs(OUT, exist_ok=True)

TUBULE = ["Slc34a1", "Lrp2", "Cubn", "Fbp1", "Acy3", "Slc27a2", "Cyp2e1",
          "Cyp4b1", "Kap", "Gatm", "Miox", "Umod"]

def read_list(p):
    with open(p, encoding="utf-8") as f:
        return [l.strip() for l in f if l.strip()]

# ---------------------------------------------------------------- data
ab = sc.read_h5ad(H5AD, backed="r")                      # open without loading everything
mask = ((ab.obs["immune_celltype"] == CELLTYPE) &
        (ab.obs["condition_simple"].isin(["micro", "control"]))).values
try:
    adata = ab[mask].to_memory()
except Exception:
    adata = ab.to_memory()[mask].copy()
ab.file.close()
adata.raw = None        # the file carries .raw = raw counts; rank_genes_groups would silently use it

# raw counts: layers["counts"] if present, else .X if it holds integers
if "counts" in adata.layers:
    adata.X = adata.layers["counts"].copy()
else:
    x = adata.X[:200].toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X[:200])
    if not np.allclose(x, np.round(x)):
        raise SystemExit("No raw counts found (no layers['counts'] and .X is not integer). Tell Claude.")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
print(pd.crosstab(adata.obs["tissue"], adata.obs["condition_simple"]))

def wilcox(ad, label):
    n = ad.obs["condition_simple"].value_counts()
    if n.get("micro", 0) < MIN_CELLS or n.get("control", 0) < MIN_CELLS:
        print(f"[skip] {label}: {dict(n)}")
        return None
    sc.tl.rank_genes_groups(ad, "condition_simple", groups=["micro"],
                            reference="control", method="wilcoxon", pts=True, use_raw=False)
    df = sc.get.rank_genes_groups_df(ad, group="micro")
    df["analysis"] = label
    df["mean_expr"] = np.asarray(ad.X.mean(axis=0)).ravel()[
        [ad.var_names.get_loc(g) for g in df["names"]]]
    return df.rename(columns={"names": "gene"})

res = {}
res["wilcoxon_kidney"] = wilcox(adata[adata.obs["tissue"] == "kidney"].copy(), "wilcoxon_kidney")
res["wilcoxon_pooled"] = wilcox(adata[adata.obs["tissue"].isin(["kidney", "lung"])].copy(), "wilcoxon_pooled")
res = {k: v for k, v in res.items() if v is not None}
pd.concat(res.values()).to_csv(f"{OUT}/wilcoxon_macrophage_all.csv", index=False)

# ---------------------------------------------------------------- DESeq2 sets
bg = set(read_list("results/gene_lists/background.txt"))
deseq = {
    "pooled":      {"up": set(read_list("results/gene_lists/pooled_up.txt")), "down": set(read_list("results/gene_lists/pooled_down.txt"))},
    "kidney_only": {"up": set(read_list("results/gene_lists/kidney_only_up.txt")), "down": set(read_list("results/gene_lists/kidney_only_down.txt"))},
}
pairs = [("wilcoxon_pooled", "pooled"), ("wilcoxon_kidney", "kidney_only")]

rows, wonly_all = [], []
for wname, dname in pairs:
    if wname not in res:
        continue
    w = res[wname]
    w = w[w["gene"].isin(bg)]                  # same tested-gene universe as DESeq2
    sig = w[w["pvals_adj"] < PADJ]
    w_up = set(sig.loc[sig["logfoldchanges"] > 0, "gene"])
    w_dn = set(sig.loc[sig["logfoldchanges"] < 0, "gene"])
    d_up, d_dn = deseq[dname]["up"], deseq[dname]["down"]
    d_all, w_all = d_up | d_dn, w_up | w_dn
    shared = d_all & w_all
    agree = len((d_up & w_up) | (d_dn & w_dn))
    only = sig[~sig["gene"].isin(d_all)].copy()
    only["tubule_panel"] = only["gene"].isin(TUBULE)
    only["analysis"] = wname
    # expression rank among all tested genes (0-1), high = highly expressed
    only["expr_percentile"] = only["mean_expr"].apply(lambda x: (w["mean_expr"] < x).mean())
    wonly_all.append(only)
    rows.append({
        "comparison": f"{wname} vs DESeq2 {dname}",
        "n_tested_genes": len(w),
        "n_DESeq2_sig": len(d_all),
        "n_Wilcoxon_sig": len(w_all),
        "n_overlap": len(shared),
        "pct_DESeq2_recovered_by_Wilcoxon": round(100 * len(shared) / max(len(d_all), 1), 1),
        "pct_Wilcoxon_also_in_DESeq2": round(100 * len(shared) / max(len(w_all), 1), 1),
        "direction_agreement_overlap_pct": round(100 * agree / max(len(shared), 1), 1),
        "n_Wilcoxon_only": len(only),
        "Wilcoxon_only_median_expr_percentile": round(only["expr_percentile"].median(), 2) if len(only) else np.nan,
        "Wilcoxon_only_tubule_genes": int(only["tubule_panel"].sum()),
    })

summary = pd.DataFrame(rows)
summary.to_csv(f"{OUT}/comparison_summary.csv", index=False)
if wonly_all:
    pd.concat(wonly_all).sort_values("pvals_adj").to_csv(f"{OUT}/wilcoxon_only_genes.csv", index=False)
print(summary.T)

# ---------------------------------------------------------------- plot
fig, axes = plt.subplots(1, len(rows), figsize=(5 * len(rows), 4), squeeze=False)
for ax, r in zip(axes[0], rows):
    labels = ["DESeq2 only", "shared", "Wilcoxon only"]
    vals = [r["n_DESeq2_sig"] - r["n_overlap"], r["n_overlap"], r["n_Wilcoxon_sig"] - r["n_overlap"]]
    ax.bar(labels, vals, color=["#4C72B0", "#55A868", "#C44E52"])
    for i, v in enumerate(vals):
        ax.text(i, v, str(v), ha="center", va="bottom")
    ax.set_title(r["comparison"], fontsize=9)
    ax.set_ylabel("significant genes (padj<0.05)")
plt.tight_layout()
plt.savefig(f"{OUT}/overlap.png", dpi=200)
