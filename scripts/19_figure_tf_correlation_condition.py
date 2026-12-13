# 19_figure_tf_correlation_condition.py
# Draws the TF activity, log2FC correlation and condition-proportion figures from saved files (no re-analysis).
#   1) TF activity           <- tf_activity_kidney_only.csv, tf_activity_kidney_lung.csv  (saved by the TF script)
#   2) log2FC correlation    <- deseq2_kidney_only_all.csv.gz, deseq2_kidney_lung_all.csv.gz (saved by script 13; skipped if missing)
#   3) condition proportions <- adata_immune_final.h5ad (obs only)
# The per-lineage subtype UMAPs and the macrophage subtype figures come from 11_immune_subtype_annotation.py.
# The TF csv files are written by 15_tf_activity_ambient.py (results/).
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Work in the folder that contains this script (Spyder may run it from another working directory)
try:
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
except NameError:
    pass
print("working dir:", os.getcwd())
print("files found here:", sorted(f for f in os.listdir(".") if f.endswith((".csv", ".gz", ".h5ad"))))

H5AD = "adata_immune_final.h5ad"
if not os.path.exists(H5AD) and os.path.exists("processed/immune_cells_condition.h5ad"):
    H5AD = "processed/immune_cells_condition.h5ad"
OUT = "figures_english"
os.makedirs(OUT, exist_ok=True)

# ---------------- 1) TF activity ----------------
def _find(f):
    for cand in (f, f[:-3] if f.endswith(".gz") else f, os.path.join("results", f)):
        if os.path.exists(cand):
            return cand
    return f


files = {"Kidney only": _find("tf_activity_kidney_only.csv"), "Kidney + lung": _find("tf_activity_kidney_lung.csv")}
if all(os.path.exists(f) for f in files.values()):
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.5), sharex=True)
    for ax, (title, f) in zip(axes, files.items()):
        d = pd.read_csv(f, index_col=0)
        d = d["score"] if "score" in d.columns else d["skor"]   # "skor" in older output files
        r = d.reindex(d.abs().sort_values(ascending=False).index).head(15)[::-1]
        ax.barh(r.index, r.values, color=["#d62728" if v > 0 else "#1f77b4" for v in r.values])
        ax.axvline(0, c="grey", lw=.5)
        ax.set_title(title)
        ax.set_xlabel("TF activity score (ULM)")
    plt.tight_layout()
    plt.savefig(f"{OUT}/tf_activity_macrophage.png", dpi=300)
    plt.close()
else:
    print("TF csv files not found, skipped (rerun 15_tf_activity_ambient.py to create them).")

# ---------------- 2) log2FC correlation ----------------
from scipy.stats import spearmanr
fk, fp = _find("deseq2_kidney_only_all.csv.gz"), _find("deseq2_kidney_lung_all.csv.gz")
CT = "Myeloid_Macrophages"
if os.path.exists(fk) and os.path.exists(fp):
    ko = pd.read_csv(fk)
    ko = ko[(ko.celltype == CT) & (ko.comparison == "micro_vs_control")].set_index("gene")[["log2FoldChange", "padj"]]
    kl = pd.read_csv(fp)
    kl = kl[kl.celltype == CT].set_index("gene")[["log2FoldChange", "padj"]]
    m = ko.join(kl, how="inner", lsuffix="_kidney", rsuffix="_kl").dropna()
    sk, sl = m["padj_kidney"] < 0.05, m["padj_kl"] < 0.05
    m["grp"] = np.select([sk & sl, sk & ~sl, ~sk & sl],
                         ["Significant in both", "Kidney only", "Kidney + lung only"], default="Not significant")
    col = {"Significant in both": "#d62728", "Kidney only": "#1f77b4",
           "Kidney + lung only": "#2ca02c", "Not significant": "#cccccc"}
    rho = spearmanr(m["log2FoldChange_kidney"], m["log2FoldChange_kl"])[0]
    fig, ax = plt.subplots(figsize=(6, 6))
    for g in ["Not significant", "Kidney only", "Kidney + lung only", "Significant in both"]:
        s = m[m.grp == g]
        ax.scatter(s["log2FoldChange_kidney"], s["log2FoldChange_kl"], s=10 if g == "Not significant" else 18,
                   c=col[g], alpha=.7, label=f"{g} (n={len(s)})", linewidths=0)
    lim = np.nanmax(np.abs(m[["log2FoldChange_kidney", "log2FoldChange_kl"]].values)) * 1.05
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=.8)
    ax.axhline(0, c="grey", lw=.5); ax.axvline(0, c="grey", lw=.5)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("log2FC, kidney only")
    ax.set_ylabel("log2FC, kidney + lung (tissue-adjusted)")
    ax.set_title(f"Macrophages: Spearman rho = {rho:.2f}")
    ax.legend(frameon=False, fontsize=8)
    plt.tight_layout()
    plt.savefig(f"{OUT}/macrophage_log2fc_correlation.png", dpi=300)
    plt.close()
else:
    print("DESeq2 csv.gz files not found, skipped (they are written by 13_pseudobulk_deseq2.py).")

# ---------------- 3) condition proportions (control, micro, nano) ----------------
# nano is part of the integration, so it is shown here; it is excluded from the downstream analyses.
# Kidney nano cells have NaN in `condition_simple` (their source label is "Nanoplastic"), so the
# nano group is rebuilt here from `condition_simple`, filling the gaps from the source label.
import scanpy as sc
if os.path.exists(H5AD):
    obs = sc.read_h5ad(H5AD, backed="r").obs.copy()
    cond = obs["condition_simple"].astype(object)
    cond[cond.isna() & (obs["condition"].astype(str) == "Nanoplastic")] = "nano"
    obs["cond_plot"] = cond
    print(obs["cond_plot"].value_counts(dropna=False))      # should have no NaN left
    o = obs[obs["cond_plot"].isin(["control", "micro", "nano"])]
    pct = pd.crosstab(o["immune_celltype"], o["cond_plot"], normalize="index")[["control", "micro", "nano"]] * 100
    pct.plot(kind="bar", stacked=True, figsize=(10, 6), colormap="Set2")
    plt.title("Condition proportions in immune cell types")
    plt.ylabel("Percentage (%)")
    plt.xlabel("Immune cell type")
    plt.xticks(rotation=45, ha="right")
    plt.legend(title="Condition", bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(f"{OUT}/immune_celltype_condition_barplot.png", dpi=300)
    plt.close()
else:
    print(f"{H5AD} not found, skipped.")
print("done ->", OUT)
