# -*- coding: utf-8 -*-
# ============================================================
# 17. CELL-CELL COMMUNICATION (LIANA), micro vs control
#
# This is the analysis script as it was run (same logic, same parameters);
# only comments and layout were tidied for the repository.
#
# Input : processed/{lung,kidney,vessel}_qc.h5ad   (QC-filtered datasets, raw counts in layers["counts"])
#         processed/immune_cells_condition.h5ad    (= adata_immune_final.h5ad; fine labels in `immune_celltype`)
# Output: liana_all_results.csv.gz, liana_condition_comparison.csv,
#         liana_condition_comparison_filtered.csv, liana_macrophage_counts.png
#
# Note: PCA / neighbours / Leiden are re-computed here on all cells (no seed is
# fixed), so counts can shift by a few interactions between runs. The numbers in
# the manuscript come from a single saved run.
# ============================================================
import gc
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import liana as li
import matplotlib.pyplot as plt

gc.collect()

IMMUNE_H5AD = "processed/immune_cells_condition.h5ad"

# ------------------------------------------------------------
# 0. Read and merge the three datasets
# ------------------------------------------------------------
lung = sc.read_h5ad("processed/lung_qc.h5ad")
kidney = sc.read_h5ad("processed/kidney_qc.h5ad")
vessel = sc.read_h5ad("processed/vessel_qc.h5ad")

for a, name in [(lung, "lung"), (kidney, "kidney"), (vessel, "vessel")]:
    a.obs["dataset"] = name
    a.obs["tissue"] = name

# Vessel has no sample_id: build one from the condition
vessel.obs["sample_id"] = "vessel_" + vessel.obs["condition"].map(
    {"Control": "Control", "Microplastic": "Micro"}).astype(str)

adata = ad.concat([lung, kidney, vessel], join="inner", merge="same", index_unique="-")
print(adata)
print(adata.obs["sample_id"].value_counts())

# ------------------------------------------------------------
# 1. Coarse cell-type labels for ALL cells (HVG -> neighbours -> Leiden -> marker scores)
# ------------------------------------------------------------
adata.raw = adata.copy()                     # keep all genes

sc.pp.highly_variable_genes(adata, layer="counts", flavor="seurat_v3",
                            batch_key="dataset", n_top_genes=3000, subset=False)
adata_hvg = adata[:, adata.var.highly_variable].copy()

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

sc.pp.neighbors(adata, n_neighbors=10, n_pcs=21)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.5)
sc.pl.umap(adata, color=["leiden"])

sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")
sc.pl.rank_genes_groups(adata, n_genes=20, sharey=False)

marker_sets = {
    # immune (shared across tissues)
    "T_Cells":             ["Cd3d", "Cd3e", "Trac", "Il7r", "Lck", "Cd2", "Cd247"],
    "NK_Cytotoxic_T":      ["Nkg7", "Gnly", "Gzmb", "Gzma", "Ccl5", "Klrd1", "Klrk1", "Prf1"],
    "B_Cells":             ["Ms4a1", "Cd79a", "Cd79b"],
    "Plasma_Cells":        ["Mzb1", "Jchain", "Igkc"],
    "Myeloid_Macrophages": ["Lyz2", "Cd68", "Aif1", "C1qa", "C1qb", "Adgre1", "Csf1r", "Tyrobp", "Fcgr3"],
    "Dendritic_APC":       ["H2-Ab1", "H2-Aa", "Cd74", "Fcer1a"],
    "Neutrophil":          ["S100a8", "S100a9", "Cxcr2", "Retnlg"],
    # non-immune, shared
    "Endothelial":         ["Pecam1", "Vwf", "Kdr", "Cldn5", "Egfl7"],
    "Fibroblasts":         ["Col1a1", "Col1a2", "Dcn", "Lum", "Col3a1"],
    "Schwann_Neuronal":    ["Kcna1", "Sox10", "Erbb3", "Mpz", "Plp1"],
    # kidney
    "PT":                  ["Slc27a2", "Lrp2", "Gatm", "Slc5a12", "Slc22a6"],
    "TAL":                 ["Umod", "Slc12a1", "Cldn10"],
    "CNT":                 ["Calb1", "Slc8a1"],
    "DCT":                 ["Slc12a3", "Pvalb"],
    "CD_PC":               ["Aqp2", "Aqp3", "Hsd11b2"],
    "CD_IC":               ["Atp6v1b1", "Atp6v0d2", "Foxi1"],
    "Podocyte":            ["Nphs1", "Nphs2", "Podxl", "Synpo"],
    "Thin_Limb":           ["Bst1"],
    # lung
    "Lung_AT1":            ["Ager", "Hopx", "Aqp5", "Cldn18"],
    "Lung_AT2":            ["Sftpb", "Sftpc", "Sftpd", "Slc34a2"],
    "Lung_Club":           ["Scgb1a1", "Cyp2f2"],
    "Lung_Ciliated":       ["Foxj1", "Dnai1", "Tppp3"],
    # vessel
    "SMC_Contractile":     ["Acta2", "Myh11", "Tagln", "Cnn1"],
    "Adventitial_Fib":     ["Pdgfra", "Dpt", "Pi16", "Cd34"],
    "Pericyte":            ["Rgs5", "Kcnj8", "Ndufa4l2"],
    "Mesothelial":         ["Msln", "Upk3b"],
    "PVAT_Adipocyte":      ["Adipoq", "Plin1", "Scd1"],
}

for celltype, genes in marker_sets.items():
    present = [g for g in genes if g in adata.var_names]
    if not present:
        print(f"{celltype}: no marker genes found.")
        continue
    print(f"{celltype}: genes found:", present)
    sc.pl.umap(adata, color=present, title=[f"{celltype}: {g}" for g in present],
               frameon=False, size=20, ncols=3)

scores = {}
for celltype, genes in marker_sets.items():
    valid = [g for g in genes if g in adata.var_names]
    if valid:
        sc.tl.score_genes(adata, valid, score_name=f"score_{celltype}", use_raw=False)
        scores[celltype] = f"score_{celltype}"

score_cols = list(scores.values())
cluster_mean = adata.obs.groupby("leiden", observed=True)[score_cols].mean()
cluster_to_celltype = {c: cluster_mean.loc[c].idxmax().replace("score_", "")
                       for c in cluster_mean.index}
adata.obs["celltype"] = adata.obs["leiden"].map(cluster_to_celltype).astype("category")

# ------------------------------------------------------------
# 2. Settings
# ------------------------------------------------------------
SEED = 0
MAX_CELLS = 300      # at most this many cells per cell type (balance between conditions)
MIN_CELLS = 20       # cell types with fewer cells are dropped
MACROPHAGE = "Myeloid_Macrophages"
AMBIENT = {"Slc34a1", "Lrp2", "Cubn", "Fbp1", "Acy3", "Slc27a2", "Cyp2e1",
           "Cyp4b1", "Kap", "Gatm", "Miox", "Umod"}      # ambient-RNA suspect genes

# sample / condition label -> simplified condition
condition_map = {
    "Ctrl": "control", "S": "nano", "M": "nano", "L": "micro",
    "CR": "control", "PE01": "nano", "PET01": "nano", "PET1": "micro",
    "Control": "control", "Microplastic": "micro",
}

# ------------------------------------------------------------
# 3. Fine immune labels (frozen annotation) replace the coarse ones for immune cells
# ------------------------------------------------------------
adata_immune = sc.read_h5ad(IMMUNE_H5AD)
if not adata_immune.obs_names.isin(adata.obs_names).all():
    raise ValueError("adata_immune cell names do not match adata, stop and check.")
lab = adata.obs["celltype"].astype(str).copy()
lab.loc[adata_immune.obs_names] = adata_immune.obs["immune_celltype"].astype(str).values
adata.obs["cc_label"] = lab.values

adata.obs["condition_simple"] = adata.obs["condition"].map(condition_map)
adata = adata[adata.obs["condition_simple"].isin(["control", "micro"])]   # nano is excluded

rng = np.random.default_rng(SEED)


def subsample(a):
    keep = []
    for ct, idx in a.obs.groupby("cc_label", observed=True).indices.items():
        if len(idx) < MIN_CELLS:
            continue
        keep.extend(rng.choice(idx, size=min(len(idx), MAX_CELLS), replace=False))
    keep = np.sort(keep)
    a = a[keep]
    raw = a.layers["counts"] if "counts" in a.layers else a.X
    return ad.AnnData(X=raw.copy(), obs=a.obs[["cc_label"]].copy(),
                      var=pd.DataFrame(index=a.var_names))


# ------------------------------------------------------------
# 4. LIANA per tissue x condition
# ------------------------------------------------------------
results = []
present_types = {}      # (tissue, condition) -> cell types kept (used for the composition filter below)
for tissue in ["kidney", "lung", "vessel"]:
    for cond in ["control", "micro"]:
        sub = adata[(adata.obs["dataset"] == tissue) &
                    (adata.obs["condition_simple"] == cond)]
        if sub.n_obs == 0:
            continue
        sub = subsample(sub)
        sub.obs["cc_label"] = sub.obs["cc_label"].astype(str).astype("category")
        print(f"\n{tissue} / {cond}: {sub.obs['cc_label'].value_counts().to_dict()}")
        present_types[(tissue, cond)] = set(sub.obs["cc_label"])
        if sub.obs["cc_label"].nunique() < 2:
            print("  not enough cell types, skipped")
            continue
        sc.pp.normalize_total(sub, target_sum=1e4)
        sc.pp.log1p(sub)
        li.mt.rank_aggregate(sub, groupby="cc_label", resource_name="mouseconsensus",
                             expr_prop=0.1, min_cells=MIN_CELLS, use_raw=False,
                             n_perms=1000, seed=SEED, verbose=False)
        res = sub.uns["liana_res"].copy()
        res["tissue"], res["condition"] = tissue, cond
        results.append(res)

tum = pd.concat(results, ignore_index=True)

# drop interactions whose ligand/receptor is an ambient-RNA suspect
def has_ambient(x):
    return any(g in AMBIENT for g in str(x).split("_"))

tum = tum[~(tum["ligand_complex"].map(has_ambient) | tum["receptor_complex"].map(has_ambient))]
tum.to_csv("liana_all_results.csv.gz", index=False)

# ------------------------------------------------------------
# 5. Compare conditions (significant = both ranks <= 0.05)
# ------------------------------------------------------------
tum["significant"] = (tum["magnitude_rank"] <= 0.05) & (tum["specificity_rank"] <= 0.05)
key = ["tissue", "source", "target", "ligand_complex", "receptor_complex"]
p = tum.pivot_table(index=key, columns="condition", values="significant",
                    aggfunc="max").fillna(False)
for c in ["control", "micro"]:
    if c not in p.columns:
        p[c] = False
p["status"] = np.select([p["micro"] & ~p["control"], ~p["micro"] & p["control"],
                         p["micro"] & p["control"]],
                        ["gained in micro", "lost in micro", "unchanged"], default="none")
p = p[p["status"] != "none"].reset_index()
p["macrophage_related"] = (p["source"] == MACROPHAGE) | (p["target"] == MACROPHAGE)

print("\n=== Significant interactions (all cell types) ===")
print(p.groupby(["tissue", "status"]).size().unstack(fill_value=0))
print("\n=== Macrophage-related ===")
print(p[p["macrophage_related"]].groupby(["tissue", "status"]).size().unstack(fill_value=0))
p.to_csv("liana_condition_comparison.csv", index=False)

# ------------------------------------------------------------
# 6. Composition filter (reported in the manuscript)
#    "gained"/"lost" is only meaningful for cell types present in BOTH conditions
#    (e.g. kidney Neutrophil and Dendritic_APC exist only in micro; lung Plasma_Cells
#    only in control), so interactions involving other cell types are removed.
# ------------------------------------------------------------
common = {t: present_types[(t, "control")] & present_types[(t, "micro")]
          for t in ["kidney", "lung", "vessel"]
          if (t, "control") in present_types and (t, "micro") in present_types}
pf = p[p.apply(lambda r: r["tissue"] in common and
               r["source"] in common[r["tissue"]] and r["target"] in common[r["tissue"]],
               axis=1)]
pf.to_csv("liana_condition_comparison_filtered.csv", index=False)

print("\n=== Composition-filtered counts (all cell types) ===")
print(pf.groupby(["tissue", "status"]).size().unstack(fill_value=0))
print("\n=== Composition-filtered counts (macrophage-related) ===")
cnt = pf[pf["macrophage_related"]].groupby(["tissue", "status"]).size().unstack(fill_value=0)
print(cnt)

# top macrophage interactions gained in micro
mic = tum[tum["condition"] == "micro"]
top = pf[(pf["status"] == "gained in micro") & pf["macrophage_related"]]
top = top.merge(mic[key + ["magnitude_rank", "specificity_rank"]], on=key, how="left")
top = top.sort_values(["specificity_rank", "magnitude_rank"]).head(40)
print("\n=== Top macrophage interactions gained in micro ===")
print(top[["tissue", "source", "target", "ligand_complex", "receptor_complex",
           "magnitude_rank", "specificity_rank"]].to_string(index=False))

# plot
cnt.plot(kind="bar", figsize=(6, 4), color=["#cccccc", "#1f77b4", "#d62728"][:cnt.shape[1]])
plt.ylabel("Number of significant interactions")
plt.title("Macrophage-related communication")
plt.tight_layout()
plt.savefig("liana_macrophage_counts.png", dpi=300)
plt.show()
