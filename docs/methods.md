**Methods**
This file summarises the analysis in the order of the scripts. The full Methods section is in the manuscript.
**Data**
Public scRNA-seq datasets from microplastic-exposed mice: kidney (OMIX007490; oral polystyrene 50 nm, 500 nm and 5 um, two replicates per group), vessel (GSE306246; control and 1 um polystyrene, one sample each) and lung (GSE324602; control and three exposure groups given by intranasal instillation for 8 weeks, one sample each). Lung groups are labelled PE01, PET01 and PET1 in the supplementary file names (PE100, PVC100 and PVC1 in the GEO titles): polyethylene 100 nm, polyvinyl chloride 100 nm and polyvinyl chloride 1 um. Only `micro` and `control` are analysed. The `nano` groups are excluded: they are not represented in all three datasets (vessel has none) and combine different sizes and polymers (kidney 50 nm and 500 nm polystyrene; lung 100 nm polyethylene and polyvinyl chloride).
**Quality control (01)**
Scanpy 1.11.5. Cells with < 200 genes and genes in < 3 cells removed first. Kidney: 500-6,000 genes, < 50,000 UMI, < 15% mitochondrial reads. Vessel: 2,000-10,000 genes, < 250,000 UMI, < 10% mitochondrial. Lung: 500-4,000 genes, < 20,000 UMI, < 10% mitochondrial. Doublets were predicted with the Scrublet algorithm implemented in Scanpy (`sc.pp.scrublet`; per sample for kidney, per condition group for vessel and lung) and removed. Raw counts are kept in `layers["counts"]`.
Merging, coarse annotation and integration (02-05)
Datasets were merged on shared genes (inner join; 102,884 cells: kidney 60,171, lung 33,008, vessel 9,705; 14,629 genes). 3,000 highly variable genes (`seurat_v3`, batch = dataset). Normalisation to 10,000 counts and log1p; neighbour graph (10 neighbours, 21 PCs) and Leiden (resolution 0.5), not batch corrected. Coarse labels were assigned per cluster from marker-gene scores (`sc.tl.score_genes`). A selective scVI model (2 layers, 30 latent dimensions, all cells) used dataset as batch for immune cells and dataset + coarse cell type for non-immune cells.
**Immune cells (06-08)**
Immune cells (26,673) were re-clustered on the scVI latent space (15 neighbours, Leiden 0.4; 14 clusters) and labelled from z-scored marker sets (T, NK/cytotoxic T, B, plasma, macrophages, dendritic/APC, neutrophils). Conditions were collapsed into control, micro and nano (`condition_simple`).
**Subtypes (11)**
Each lineage with >= 30 cells was sub-clustered (15 neighbours, Leiden 0.4) and each sub-cluster received the subtype with the highest mean marker-set score. Marker genes absent from the merged gene set (for example Cx3cr1, Ly6c2, Ear2, Marco, Krt79) could not be used. Subtypes are descriptive.
**Pseudobulk differential expression (12)**
Raw counts summed per sample and cell type (>= 10 cells per sample; genes with >= 10 total counts). PyDESeq2 0.5.2, micro vs control: kidney-only (`~ condition`) and pooled kidney + lung (`~ tissue + condition`; each lung group a single pseudo-sample). Adjusted P < 0.05, no fold-change cut-off. Vessel has too few macrophages and is not tested.
**Enrichment (13)**
Up- and down-regulated macrophage gene lists (shared, pooled, kidney-only) were analysed in g:Profiler (g:GOSt, version e114_eg62_p19_9dc92ac8, database updated 20 March 2026; GO:BP and KEGG; g:SCS correction; custom background of the 8,491 genes tested in both models).
**Ambient RNA and transcription factors (14)**
Tubule-gene panel CPM per macrophage pseudobulk sample as ambient-RNA check. TF activities with decoupler 2.1.4 (ULM) on signed -log10(P) from DESeq2, using CollecTRI and DoRothEA (A-C) with human regulons converted to mouse symbols; TFs with < 5 targets discarded.
**Wilcoxon comparison (15)**
Cell-level Wilcoxon rank-sum test (log-normalised data; `.raw` removed) for macrophages, compared with the pseudobulk gene sets (overlap, direction, expression level of Wilcoxon-only genes). DESeq2 gene sets are used for all downstream analyses.
**Cell-cell communication (16)**
LIANA 1.10.0 `rank_aggregate` with `mouseconsensus`, per tissue and condition; expression proportion >= 0.1; 1,000 permutations (seed 0); <= 300 cells per cell type; cell types with < 20 cells excluded; significant when magnitude and specificity ranks <= 0.05; ambient-associated genes removed. Interactions were labelled gained, lost or unchanged using only cell types present in both conditions. Results are descriptive.
**Reproducibility**
scVI training, the neighbour graph and Leiden clustering are stochastic and seeds are not fixed. Each stage writes its output to `processed/` and the next reads it, so all results come from one saved run. Preliminary repeated runs gave broadly similar but not identical numbers.
