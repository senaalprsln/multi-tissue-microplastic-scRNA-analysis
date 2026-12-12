# 13_pseudobulk_deseq2.py
# Pseudobulk differential expression (PyDESeq2), micro vs control, per immune cell type.
#
# Two models are fitted for every cell type:
#   (i)  kidney-only : design ~ condition, real biological replicates
#                      (Ctrl_1/2 vs L_5um_1/2)
#   (ii) pooled      : kidney + lung (+ vessel, which drops out for lack of cells),
#                      design ~ tissue + condition. Kidney keeps its biological
#                      replicates; each lung/vessel group is one pseudo-sample
#                      (lung_Control, lung_Micro, vessel_Control, vessel_Micro).
#
# Filters: a sample-cell-type combination needs >= 10 cells; genes need >= 10 total
# counts across the retained samples. Significance: adjusted P < 0.05 (no LFC cut-off).
#
# Input : processed/immune_cells_condition.h5ad  (raw counts in layers["counts"])
# Output: results/deseq2_kidney_only_all.csv.gz
#         results/deseq2_kidney_lung_all.csv.gz
#         results/macrophage_log2fc_correlation.png

import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, pearsonr
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

os.makedirs("results", exist_ok=True)

MIN_CELLS = 10        # minimum cells per sample-cell-type pseudobulk
MIN_COUNTS = 10       # minimum total counts per gene
adata_immune = sc.read_h5ad("processed/immune_cells_condition.h5ad")

# Only control and micro are analysed (nano is excluded from all downstream analyses)
adata_immune = adata_immune[adata_immune.obs["condition_simple"].isin(["control", "micro"])].copy()
adata_immune.obs["condition"] = adata_immune.obs["condition_simple"].map(
    {"control": "Control", "micro": "Micro"})


def pseudobulk(cells, sample_col, extra_cols):
    """Sum raw counts per sample; return (counts, metadata)."""
    names = cells.obs[sample_col].unique()
    rows, meta = [], []
    for s in names:
        mask = (cells.obs[sample_col] == s).values
        rows.append(np.asarray(cells.layers["counts"][mask].sum(axis=0)).ravel())
        info = cells.obs.loc[cells.obs[sample_col] == s, extra_cols].iloc[0]
        meta.append({"sample": s, **info.to_dict()})
    counts = pd.DataFrame(rows, index=names, columns=cells.var_names)
    return counts, pd.DataFrame(meta).set_index("sample")


# ------------------------------------------------------------
# (ii) Pooled model: ~ tissue + condition
# ------------------------------------------------------------
pb = adata_immune.copy()
pb.obs["sample"] = pb.obs["sample_id"].astype(str)
for tissue in ["lung", "vessel"]:           # one pseudo-sample per tissue x condition
    m = pb.obs["tissue"] == tissue
    pb.obs.loc[m, "sample"] = f"{tissue}_" + pb.obs.loc[m, "condition"].astype(str)

print("\nPseudobulk samples:")
print(pb.obs[["sample", "sample_id", "tissue", "condition"]].drop_duplicates().sort_values("sample"))

pooled = []
for celltype in pb.obs["immune_celltype"].dropna().unique():
    print(f"\nRunning pooled DESeq2: {celltype}")
    ct = pb[pb.obs["immune_celltype"] == celltype].copy()
    n = ct.obs["sample"].value_counts()
    ct = ct[ct.obs["sample"].isin(n[n >= MIN_CELLS].index)].copy()
    if ct.obs["sample"].nunique() < 2:
        print("  Not enough samples, skipping.")
        continue
    counts, meta = pseudobulk(ct, "sample", ["tissue", "condition"])
    counts = counts.loc[:, counts.sum(axis=0) >= MIN_COUNTS]
    if counts.shape[1] == 0:
        continue
    try:
        dds = DeseqDataSet(counts=counts.astype(int), metadata=meta,
                           design_factors=["tissue", "condition"], refit_cooks=True)
        dds.deseq2()
        stat = DeseqStats(dds, contrast=("condition", "Micro", "Control"))
        stat.summary()
        res = stat.results_df.copy()
        res["celltype"] = celltype
        res["gene"] = res.index
        pooled.append(res)
    except Exception as e:
        print(f"  DESeq2 error: {e}")

deseq_results = pd.concat(pooled, ignore_index=True)
deseq_results.to_csv("results/deseq2_kidney_lung_all.csv.gz", index=False)
print("\nSignificant genes (padj < 0.05), pooled model:")
print(deseq_results[deseq_results["padj"] < 0.05].groupby("celltype").size())

# ------------------------------------------------------------
# (i) Kidney-only model: ~ condition
# ------------------------------------------------------------
kidney = adata_immune[adata_immune.obs["dataset"] == "kidney"].copy()
print("\nKidney samples:")
print(kidney.obs.groupby(["sample_id", "condition_simple"], observed=True).size())

kid = []
for celltype in kidney.obs["immune_celltype"].dropna().unique():
    print(f"\nRunning kidney-only DESeq2: {celltype}")
    ct = kidney[kidney.obs["immune_celltype"] == celltype].copy()
    n = ct.obs["sample_id"].value_counts()
    ct = ct[ct.obs["sample_id"].isin(n[n >= MIN_CELLS].index)].copy()
    if ct.obs["sample_id"].nunique() < 4:
        print("  Fewer than 4 samples, skipping.")
        continue
    counts, meta = pseudobulk(ct, "sample_id", ["condition_simple"])
    meta = meta.rename(columns={"condition_simple": "condition"})
    if not (meta["condition"].value_counts() >= 2).all() or meta["condition"].nunique() < 2:
        print("  Not enough replicates per condition, skipping.")
        continue
    counts = counts.loc[:, counts.sum(axis=0) >= MIN_COUNTS]
    try:
        dds = DeseqDataSet(counts=counts.astype(int), metadata=meta,
                           design_factors="condition", ref_level=("condition", "control"))
        dds.deseq2()
        stat = DeseqStats(dds, contrast=("condition", "micro", "control"))
        stat.summary()
        res = stat.results_df.copy()
        res["celltype"] = celltype
        res["gene"] = res.index
        res["comparison"] = "micro_vs_control"
        print(f"  micro vs control: {(res['padj'] < 0.05).sum()} significant genes")
        kid.append(res)
    except Exception as e:
        print(f"  DESeq2 error: {e}")

kidney_deseq_df = pd.concat(kid, ignore_index=True)
kidney_deseq_df.to_csv("results/deseq2_kidney_only_all.csv.gz", index=False)
print("\nSignificant genes (padj < 0.05), kidney-only model:")
print(kidney_deseq_df[kidney_deseq_df["padj"] < 0.05].groupby(["celltype", "comparison"]).size())

# ------------------------------------------------------------
# Macrophage: agreement between the two models
# ------------------------------------------------------------
CT = "Myeloid_Macrophages"
a = kidney_deseq_df[kidney_deseq_df["celltype"] == CT].set_index("gene")[["log2FoldChange", "padj"]]
b = deseq_results[deseq_results["celltype"] == CT].set_index("gene")[["log2FoldChange", "padj"]]
m = a.join(b, how="inner", lsuffix="_kidney", rsuffix="_kl").dropna()
sig_k, sig_kl = m["padj_kidney"] < 0.05, m["padj_kl"] < 0.05
m["group"] = np.select([sig_k & sig_kl, sig_k & ~sig_kl, ~sig_k & sig_kl],
                       ["Significant in both", "Kidney-only model only", "Pooled model only"],
                       default="Not significant")
rho, _ = spearmanr(m["log2FoldChange_kidney"], m["log2FoldChange_kl"])
r, _ = pearsonr(m["log2FoldChange_kidney"], m["log2FoldChange_kl"])
same = np.sign(m["log2FoldChange_kidney"]) == np.sign(m["log2FoldChange_kl"])
both = m["group"] == "Significant in both"
print(f"\nn genes: {len(m)} | Spearman rho = {rho:.2f} | Pearson r = {r:.2f}")
print(f"Sign agreement (all genes): {100 * same.mean():.1f}%")
print(f"Sign agreement (shared significant genes): {100 * same[both].mean():.1f}% (n = {both.sum()})")

colors = {"Significant in both": "#d62728", "Kidney-only model only": "#1f77b4",
          "Pooled model only": "#2ca02c", "Not significant": "#cccccc"}
fig, ax = plt.subplots(figsize=(6, 6))
for g in ["Not significant", "Kidney-only model only", "Pooled model only", "Significant in both"]:
    s = m[m["group"] == g]
    ax.scatter(s["log2FoldChange_kidney"], s["log2FoldChange_kl"], s=10 if g == "Not significant" else 18,
               c=colors[g], alpha=.7, label=f"{g} (n = {len(s)})", linewidths=0)
lim = np.nanmax(np.abs(m[["log2FoldChange_kidney", "log2FoldChange_kl"]].values)) * 1.05
ax.plot([-lim, lim], [-lim, lim], "k--", lw=.8)
ax.axhline(0, c="grey", lw=.5); ax.axvline(0, c="grey", lw=.5)
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_xlabel("log2 fold-change, kidney-only model")
ax.set_ylabel("log2 fold-change, pooled kidney + lung model")
ax.set_title(f"Macrophages: Spearman rho = {rho:.2f}")
ax.legend(frameon=False, fontsize=8)
plt.tight_layout()
plt.savefig("results/macrophage_log2fc_correlation.png", dpi=300)
plt.show()
