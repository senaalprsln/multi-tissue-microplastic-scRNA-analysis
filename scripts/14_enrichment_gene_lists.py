# 14_enrichment_gene_lists.py
# Writes the macrophage gene lists used for g:Profiler (https://biit.cs.ut.ee/gprofiler/gost):
# up- and down-regulated genes for the shared, pooled (kidney + lung) and kidney-only sets,
# plus the background list (all genes tested in both models).
#
# g:Profiler settings used: organism Mus musculus, sources GO:BP and KEGG, multiple-testing
# correction g:SCS (adjusted P < 0.05), custom statistical background = results/gene_lists/background.txt
#
# Input : results/deseq2_kidney_only_all.csv.gz, results/deseq2_kidney_lung_all.csv.gz
# Output: results/gene_lists/*.txt  (one gene symbol per line)

import os
import pandas as pd

CT = "Myeloid_Macrophages"
os.makedirs("results/gene_lists", exist_ok=True)

kid = pd.read_csv("results/deseq2_kidney_only_all.csv.gz")
pooled = pd.read_csv("results/deseq2_kidney_lung_all.csv.gz")

ko = kid[(kid["celltype"] == CT) & (kid["comparison"] == "micro_vs_control")].set_index("gene")
kl = pooled[pooled["celltype"] == CT].set_index("gene")

sig_ko = ko[ko["padj"] < 0.05]
sig_kl = kl[kl["padj"] < 0.05]
shared = sorted(set(sig_ko.index) & set(sig_kl.index))      # direction taken from the pooled model


def write(name, genes):
    with open(f"results/gene_lists/{name}.txt", "w") as f:
        f.write("\n".join(genes))
    print(f"{name}: {len(genes)} genes")


write("shared_up", [g for g in shared if kl.loc[g, "log2FoldChange"] > 0])
write("shared_down", [g for g in shared if kl.loc[g, "log2FoldChange"] < 0])
write("pooled_up", sig_kl.index[sig_kl["log2FoldChange"] > 0].tolist())
write("pooled_down", sig_kl.index[sig_kl["log2FoldChange"] < 0].tolist())
write("kidney_only_up", sig_ko.index[sig_ko["log2FoldChange"] > 0].tolist())
write("kidney_only_down", sig_ko.index[sig_ko["log2FoldChange"] < 0].tolist())

# Background: every gene tested (>= 10 total counts) in both models
write("background", sorted(set(kl.index) & set(ko.index)))
