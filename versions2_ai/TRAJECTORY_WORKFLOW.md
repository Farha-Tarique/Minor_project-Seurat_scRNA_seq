# Trajectory analysis plan: GSE212966 (PDAC vs adjacent normal)

**Status:** plan only, not yet run. It starts from the integrated, annotated object produced by steps 4–5 (`objects/05_annotated.rds`).

## Questions
Trajectories only make sense within a lineage, so the analysis is split into four biological questions:

| # | Lineage | Question | Expected endpoints |
|---|---|---|---|
| T1 | **Epithelial** (acinar, ductal, malignant) | How do normal acinar/ductal cells relate to malignant ductal cells? Is there an acinar-to-ductal metaplasia (ADM)-like path? | Acinar → ADM/ductal → malignant (CNV-high) |
| T2 | **CD8⁺ T cells** | Do tumour CD8⁺ T cells progress further towards exhaustion than normal-tissue CD8⁺ T cells? | Naive/memory → effector (GZMK, GZMB) → exhausted (PDCD1, HAVCR2, TOX, LAG3) |
| T3 | **Myeloid** | Do monocytes differentiate into different macrophage states in PDAC vs normal? | Classical monocyte → inflammatory / SPP1⁺ / C1Q⁺ macrophages |
| T4 | **Fibroblasts / stellate** | How do quiescent stellate cells relate to cancer-associated fibroblasts (CAF) subtypes? | Pancreatic stellate → myCAF (ACTA2) / iCAF (IL6, CXCL12) / apCAF |

## Workflow

```mermaid
flowchart TD
  A[05_annotated.rds<br/>integrated + annotated] --> B[T0: malignant cell calling<br/>inferCNV / copyKAT on epithelium]
  A --> C[Subset one lineage<br/>T1..T4]
  B --> C
  C --> D[Re-process subset<br/>re-integrate or harmony on sample,<br/>PCA, UMAP, fine clusters]
  D --> E[Root / direction<br/>markers + CytoTRACE2]
  E --> F[Pseudotime<br/>Slingshot primary, Monocle3 check]
  D --> G[RNA velocity<br/>velocyto → scVelo dynamical]
  F --> H[Genes along pseudotime<br/>tradeSeq]
  F --> I[PDAC vs NOR along trajectory<br/>condiments]
  G --> J[Agreement check<br/>velocity vs pseudotime direction]
  H --> K[Enrichment of trajectory genes<br/>clusterProfiler, TF activity decoupleR]
  I --> K
  J --> K
```

### T0. Malignant cell calling (epithelium only)
- **Method:** run **inferCNV**, or **copyKAT** for a reference-free check, on epithelial cells. Use normal-sample immune and endothelial cells as the reference.
- **Labels:** epithelial cells get `malignant` / `non-malignant` labels from their CNV score (e.g. chr7p, 8q gain; 9p, 18q loss).
- **Why:** this makes the endpoint of T1 defined by data rather than by marker genes.

### 1. Subset and re-process each lineage
- **Subset:** select the annotated cell types for the lineage, then drop doublets (`scDblFinder.class == "singlet"`).
- **Re-process:** recompute HVGs (2000) and PCA on the subset. Correct for sample with **Harmony** (`group.by = sample`); this is cheaper than rerunning CCA. Then UMAP and fine clustering (resolution 0.3–0.8).
- **Low-depth samples:** check that clusters are not driven by `NOR_IX` / `NOR_X`. Regress `nCount_RNA` or exclude these samples as a sensitivity run.

### 2. Root and direction
- **Root by biology:**
  - T1: acinar or normal ductal
  - T2: CCR7⁺ SELL⁺ naive T cells
  - T3: CD14⁺ monocytes
  - T4: quiescent stellate cells (RGS5, PDGFRB high, ACTA2 low)
- **Check:** confirm the root with **CytoTRACE2** (predicted developmental potential).

### 3. Pseudotime
- **Slingshot** (primary): on the Harmony PCs with the fine clusters, `start.clus` set to the root.
- **Monocle3** (cross-check): `learn_graph` + `order_cells`.
- **Agreement:** Spearman correlation between the two pseudotimes; we expect > 0.8.

### 4. RNA velocity
- **Counting:** run `velocyto run10x` (or `STARsolo --soloFeatures Gene Velocyto`) on the Cell Ranger BAMs to get spliced/unspliced counts. This needs the BAMs or a re-run from FASTQ.
- **Model:** import into Python and run **scVelo** in dynamical mode, with velocity streams on the lineage UMAP.
- **Caveat:** velocity is unreliable for slow, steady-state populations such as T cells. Treat it as supporting evidence, mainly for T1 and T3.

### 5. Genes that change along pseudotime
- **Fit:** **tradeSeq** `fitGAM` (nknots chosen with `evaluateK`).
- **Tests:** `associationTest` for genes that change with pseudotime, `diffEndTest` / `patternTest` to compare lineage endpoints, and `startVsEndTest`.
- **Outputs:** heatmap of smoothed expression for the top 50 genes per lineage, plus GO/KEGG enrichment of the gene modules.
- **Regulators:** TF activity along pseudotime with **decoupleR** + CollecTRI, to find the regulatory genes that drive each transition. This links back to the project's main aim.

### 6. PDAC vs normal along the trajectory (condiments)
- **Topology:** `topologyTest`, i.e. do PDAC and normal cells share one trajectory?
- **Progression:** `progressionTest`, i.e. are PDAC cells further along (e.g. more exhausted CD8⁺ T cells)?
- **Fate:** `fateSelectionTest`, i.e. is the balance between branches different (e.g. myCAF vs iCAF)?
- **Patient effects:** run the tests per patient and report how consistent the result is, so that one tumour does not drive it.

## Outputs (planned)
```
results/trajectory/
  T0_cnv_scores.csv, T0_cnv_heatmap.png
  T{1..4}_umap_pseudotime.png, T{1..4}_slingshot_curves.png
  T{1..4}_velocity_stream.png          (T1, T3)
  T{1..4}_tradeseq_association.csv, T{1..4}_pseudotime_heatmap.png
  T{1..4}_condiments_tests.csv, T{1..4}_density_by_condition.png
  T{1..4}_tf_activity_pseudotime.png
scripts/
  10_cnv_malignant.R  11_trajectory_subset.R  12_slingshot_monocle.R
  13_velocity.py      14_tradeseq.R           15_condiments.R
```

## Software to add to `environment.yml`
- **R:** slingshot, tradeSeq, condiments, monocle3, infercnv (or copykat), harmony, decoupleR, CytoTRACE2
- **Python:** velocyto, scvelo, anndata

## Compute notes
- **Memory:** work one lineage at a time (each well under 20,000 cells) to stay within 12 GB.
- **Time:** tradeSeq `fitGAM` is the slowest step. Fit on the top 2,000 HVGs with `parallel = TRUE`.
- **Velocity:** counting needs the Cell Ranger BAMs, which are about 10–20 GB per sample, so this step may need re-alignment or more disk space.
