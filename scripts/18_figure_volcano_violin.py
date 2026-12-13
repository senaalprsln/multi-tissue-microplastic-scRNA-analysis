# 18_figure_volcano_violin.py
# Volcano plots (pseudobulk DESeq2) and violin plots (selected interferon-response genes), macrophages, micro vs control.
# Uses only saved files; no analysis is re-run.
#   results/deseq2_kidney_lung_all.csv.gz, results/deseq2_kidney_only_all.csv.gz   (from 13_pseudobulk_deseq2.py)
#   processed/immune_cells_condition.h5ad (= adata_immune_final.h5ad)                                        (violin plots; raw counts in layers["counts"])
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

WORKDIR = None      # set to the folder with the input files, or None for the current folder
CT = "Myeloid_Macrophages"
PADJ = 0.05
# genes taken from the shared up-regulated list (62 genes); they are labelled on the volcano and shown as violins
VIOLIN_GENES = ["Isg15", "Irf7", "Ifit3", "Rsad2", "Usp18", "Ifitm3", "H2-K1", "Cd86"]
EXTRA_LABELS = ["Stat1", "Cxcl9", "Gbp2", "Fcgr1"]

if WORKDIR and os.path.isdir(WORKDIR):
    os.chdir(WORKDIR)
print("working dir:", os.getcwd())
OUT = "figures_english"
os.makedirs(OUT, exist_ok=True)

RED, BLUE, GREY = "#d62728", "#1f77b4", "#c8c8c8"


# ------------------------------------------------------------------ volcano
def volcano(ax, df, title, labels):
    d = df.dropna(subset=["padj", "log2FoldChange"]).copy()
    d["nl"] = -np.log10(d["padj"].clip(lower=1e-300))
    up = (d["padj"] < PADJ) & (d["log2FoldChange"] > 0)
    dn = (d["padj"] < PADJ) & (d["log2FoldChange"] < 0)
    ns = ~(up | dn)
    ax.scatter(d.loc[ns, "log2FoldChange"], d.loc[ns, "nl"], s=6, c=GREY, linewidths=0, label=f"Not significant (n={ns.sum()})")
    ax.scatter(d.loc[dn, "log2FoldChange"], d.loc[dn, "nl"], s=12, c=BLUE, linewidths=0, label=f"Down (n={dn.sum()})")
    ax.scatter(d.loc[up, "log2FoldChange"], d.loc[up, "nl"], s=12, c=RED, linewidths=0, label=f"Up (n={up.sum()})")
    ax.axhline(-np.log10(PADJ), c="grey", lw=.6, ls="--")
    ax.axvline(0, c="grey", lw=.5)
    dd = d.set_index("gene")
    # place labels without overlapping each other
    fig = ax.figure
    fig.canvas.draw()
    placed = []
    offsets = [(4, 4), (4, -11), (-6, 9), (-6, -14), (8, 16), (8, -22), (-10, 20), (-10, -26), (14, 8), (14, -14), (26, -4), (-26, 4), (22, 26), (-22, -30)]
    for g in labels:
        if g not in dd.index or not dd.loc[g, "padj"] < PADJ:
            continue
        xy = (dd.loc[g, "log2FoldChange"], dd.loc[g, "nl"])
        for dx, dy in offsets:
            a = ax.annotate(g, xy, xytext=(dx, dy), textcoords="offset points", fontsize=7, style="italic",
                            ha="left" if dx >= 0 else "right",
                            arrowprops=dict(arrowstyle="-", lw=.4, color="black"))
            bb = a.get_window_extent(fig.canvas.get_renderer())
            if not any(bb.overlaps(q) for q in placed):
                placed.append(bb)
                break
            a.remove()
        else:
            a = ax.annotate(g, xy, xytext=offsets[0], textcoords="offset points", fontsize=7, style="italic")
            placed.append(a.get_window_extent(fig.canvas.get_renderer()))
    ax.set_xlabel("log2 fold change (micro vs control)")
    ax.set_ylabel("-log10 adjusted P")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=7, loc="upper left")


def _find(f):
    for cand in (f, f[:-3] if f.endswith(".gz") else f, os.path.join("results", f)):
        if os.path.exists(cand):
            return cand
    return f


fk, fp = _find("deseq2_kidney_only_all.csv.gz"), _find("deseq2_kidney_lung_all.csv.gz")
if os.path.exists(fk) and os.path.exists(fp):
    ko = pd.read_csv(fk)
    ko = ko[(ko.celltype == CT) & (ko.comparison == "micro_vs_control")]
    kl = pd.read_csv(fp)
    kl = kl[kl.celltype == CT]
    labels = [g for g in VIOLIN_GENES + EXTRA_LABELS if g not in ("Ifit3", "H2-K1")]   # fewer labels, no overlaps
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharey=False)
    volcano(axes[0], ko, "Kidney only", labels)
    volcano(axes[1], kl, "Kidney + lung (tissue-adjusted)", labels)
    plt.tight_layout()
    plt.savefig(f"{OUT}/macrophage_volcano.png", dpi=300)
    plt.close()
    print("volcano saved")
else:
    print("DESeq2 csv.gz files not found, volcano skipped.")


# ------------------------------------------------------------------ violin
def violin_grid(expr, genes, order, palette, outfile):
    import seaborn as sns
    n = len(genes)
    ncols = 4
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.2 * ncols, 3.0 * nrows), sharex=True)
    axes = np.atleast_1d(axes).ravel()
    for ax, g in zip(axes, genes):
        sns.violinplot(data=expr, x="group", y=g, order=order, palette=palette, hue="group",
                       hue_order=order, legend=False, cut=0, inner="quartile", linewidth=.6,
                       density_norm="width", ax=ax)
        ax.set_title(g, style="italic", fontsize=10)
        ax.set_xlabel("")
        ax.set_ylabel("log-normalised expression")
        ax.tick_params(axis="x", rotation=45)
        for t in ax.get_xticklabels():
            t.set_ha("right")
    for ax in axes[n:]:
        ax.axis("off")
    plt.tight_layout()
    plt.savefig(outfile, dpi=300)
    plt.close()


H5AD = "adata_immune_final.h5ad"
if not os.path.exists(H5AD) and os.path.exists("processed/immune_cells_condition.h5ad"):
    H5AD = "processed/immune_cells_condition.h5ad"
if os.path.exists(H5AD):
    import anndata as ad
    import scipy.sparse as sp
    ab = ad.read_h5ad(H5AD, backed="r")
    o = ab.obs
    mask = ((o["immune_celltype"] == CT) & o["condition_simple"].isin(["control", "micro"]) &
            o["tissue"].isin(["kidney", "lung"])).values
    sub = ab[mask].to_memory()
    ab.file.close()
    X = sub.layers["counts"] if "counts" in sub.layers else sub.X
    X = X if sp.issparse(X) else sp.csr_matrix(X)
    X = sp.csr_matrix(X)
    tot = np.asarray(X.sum(axis=1)).ravel()
    genes = [g for g in VIOLIN_GENES if g in sub.var_names]
    missing = [g for g in VIOLIN_GENES if g not in sub.var_names]
    if missing:
        print("genes not in object:", missing)
    idx = [sub.var_names.get_loc(g) for g in genes]
    vals = np.log1p(np.asarray(X[:, idx].todense()) / tot[:, None] * 1e4)
    expr = pd.DataFrame(vals, columns=genes, index=sub.obs_names)
    expr["group"] = (sub.obs["tissue"].astype(str) + " " + sub.obs["condition_simple"].astype(str)).values
    order = ["kidney control", "kidney micro", "lung control", "lung micro"]
    palette = {"kidney control": "#9ecae1", "kidney micro": "#d62728",
               "lung control": "#9ecae1", "lung micro": "#d62728"}
    print(expr["group"].value_counts())
    violin_grid(expr, genes, order, palette, f"{OUT}/macrophage_violin_interferon_genes.png")
    print("violin saved")
else:
    print(f"{H5AD} not found, violin skipped.")
print("done ->", OUT)
