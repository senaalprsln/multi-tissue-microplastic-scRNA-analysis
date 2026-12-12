# 15_tf_activity_ambient.py
# Macrophages: (A) ambient RNA check, (B) TF activity inference (decoupler, ULM)
# Input : processed/immune_cells_condition.h5ad, results/deseq2_kidney_only_all.csv.gz,
#         results/deseq2_kidney_lung_all.csv.gz
# Output: results/tf_activity_*.csv, results/tf_activity_macrophage.png

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import matplotlib.pyplot as plt
import decoupler as dc

CT = "Myeloid_Macrophages"

# ------------------------------------------------------------
# 0. DESeq2 tabloları
# ------------------------------------------------------------
import os
os.makedirs("results", exist_ok=True)
kidney_deseq_df = pd.read_csv("results/deseq2_kidney_only_all.csv.gz")
deseq_results = pd.read_csv("results/deseq2_kidney_lung_all.csv.gz")

ko = kidney_deseq_df[(kidney_deseq_df["celltype"] == CT) &
                     (kidney_deseq_df["comparison"] == "micro_vs_control")]
kl = deseq_results[deseq_results["celltype"] == CT]

# ------------------------------------------------------------
# A. Ambient RNA kontrolü: tübül genleri makrofaj pseudobulk'ında
# ------------------------------------------------------------
adata_immune = sc.read_h5ad("processed/immune_cells_condition.h5ad")
mac = adata_immune[(adata_immune.obs["immune_celltype"] == CT) &
                   adata_immune.obs["dataset"].isin(["kidney", "lung"])].copy()
mac.obs["pb_sample"] = np.where(
    mac.obs["dataset"] == "lung",
    "lung_" + mac.obs["condition_simple"].astype(str),
    mac.obs["sample_id"].astype(str))

X = mac.layers["counts"]
X = X if sp.issparse(X) else sp.csr_matrix(X)
codes, uniq = pd.factorize(mac.obs["pb_sample"])
M = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))),
                  shape=(len(uniq), len(codes)))
pb = pd.DataFrame((M @ X).toarray(), index=uniq, columns=mac.var_names)
cpm = pb.div(pb.sum(axis=1), axis=0) * 1e6

tubul = ["Slc34a1", "Lrp2", "Cubn", "Fbp1", "Acy3", "Slc27a2", "Cyp2e1",
         "Cyp4b1", "Kap", "Gatm", "Miox", "Umod"]
makrofaj = ["C1qa", "Adgre1", "Csf1r"]
tubul_var = [g for g in tubul if g in cpm.columns]
mevcut = [g for g in tubul + makrofaj if g in cpm.columns]

print("\n=== A. Ambient RNA check (CPM per sample) ===")
print(cpm[mevcut].round(1).T)
print("\nMean tubule-gene CPM per sample:")
print(cpm[tubul_var].mean(axis=1).round(1))

# ------------------------------------------------------------
# B. TF aktivite çıkarımı (ULM) – tüm genlerin işaretli skoru
# ------------------------------------------------------------
def skor(df):
    d = df.dropna(subset=["pvalue", "log2FoldChange"]).set_index("gene")
    return np.sign(d["log2FoldChange"]) * -np.log10(d["pvalue"].clip(lower=1e-300))

mat = pd.DataFrame({"kidney_only": skor(ko), "kidney_lung": skor(kl)}).T.fillna(0)

def tf_calistir(net):
    try:                                              # decoupler >= 2.0
        return dc.mt.ulm(data=mat, net=net, tmin=5)
    except AttributeError:                            # decoupler 1.x
        return dc.run_ulm(mat=mat, net=net, source="source", target="target",
                          weight="weight", min_n=5, verbose=False, use_raw=False)

def insan_to_fare(net):
    """HCOP ortolog dosyası indirilemediği için insan ağını fare sembolüne
    basit kuralla çevir (STAT1 -> Stat1). Eşleşmeyen genler (HLA-*, MT-* ...) düşer."""
    net = net.copy()
    net["source"] = net["source"].str.capitalize()
    net["target"] = net["target"].str.capitalize()
    return net.drop_duplicates(["source", "target"])

try:                                               # decoupler >= 2.0
    net_h = dc.op.collectri(organism="human")
except AttributeError:                             # decoupler 1.x
    net_h = dc.get_collectri(organism="human", split_complexes=False)
net_collectri = insan_to_fare(net_h)
eslesen = net_collectri["target"].isin(mat.columns).mean()
print(f"Fraction of CollecTRI targets found in the data: %{100*eslesen:.1f}")
est, pv = tf_calistir(net_collectri)

# TF genlerinin kendi log2FC'si (CollecTRI ad -> fare adı: ilk harf büyük)
lfc = {"kidney_only": ko.set_index("gene")["log2FoldChange"],
       "kidney_lung": kl.set_index("gene")["log2FoldChange"]}

print("\n=== B. TF activity (CollecTRI, ULM) ===")
tablolar = {}
for k in est.index:
    r = est.loc[k].sort_values(key=abs, ascending=False).head(20)
    t = pd.DataFrame({"skor": r, "p": pv.loc[k, r.index],
                      "TF_geni_log2FC": [lfc[k].get(x.capitalize(), np.nan) for x in r.index]})
    tablolar[k] = t
    print(f"\n--- {k} ---")
    print(t.round(3))
    t.to_csv(f"results/tf_activity_{k}.csv")

# Opsiyonel: DoRothEA ile sağlamlık kontrolü
try:
    try:
        net_doro = dc.op.dorothea(organism="human", levels=["A", "B", "C"])
    except AttributeError:
        net_doro = dc.get_dorothea(organism="human", levels=["A", "B", "C"])
    net_doro = insan_to_fare(net_doro)
    est2, _ = tf_calistir(net_doro)
    print("\n=== DoRothEA: TFs with highest |score| ===")
    for k in est2.index:
        print(f"\n--- {k} ---")
        print(est2.loc[k].sort_values(key=abs, ascending=False).head(15).round(2))
    for k in est.index:
        ortak = set(est.loc[k].abs().nlargest(20).index) & set(est2.loc[k].abs().nlargest(20).index)
        print(f"\n{k}: TFs in the top 20 of both CollecTRI and DoRothEA: {sorted(ortak)}")
except Exception as e:
    print("\nDoRothEA skipped:", e)

# ------------------------------------------------------------
# Grafik
# ------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(10, 5.5), sharex=True)
for ax, k in zip(axes, est.index):
    r = est.loc[k].sort_values(key=abs, ascending=False).head(15)[::-1]
    ax.barh(r.index, r.values, color=["#d62728" if v > 0 else "#1f77b4" for v in r.values])
    ax.axvline(0, c="grey", lw=.5)
    ax.set_title(k)
    ax.set_xlabel("TF activity score (ULM)")
plt.tight_layout()
plt.savefig("results/tf_activity_macrophage.png", dpi=300)
plt.show()
