# versions2_ai: AI-assisted re-analysis of GSE212966 (PDAC vs adjacent normal)

This folder is a scripted, reproducible version of the scRNA-seq analysis in this repository. It was built and run with **Claude Code** (Anthropic's AI coding agent) working under my direction.
- **Me:** chose the dataset, the parameters and the questions, and reviewed the outputs.
- **The AI:** wrote the R pipeline, ran it, debugged it, and produced the tables and figures below.

Everything here can be rerun from the scripts with one command.

**Status (2 Dec 2026)**

| Step | Status |
|---|---|
| 1. Load + QC | ✅ done, results below |
| 2. Doublet detection | ✅ done, results below |
| 3. Ambient RNA (SoupX) + SCTransform | ✅ done, results below |
| 4. Integration + clustering | ⏳ running |
| 5. Cell-type annotation | ⏳ queued |
| 6. Per-cell-type DEG | ⏳ queued |
| 7. Global DEG + GO/KEGG | ⏳ queued |

Results for steps 4–7 will be added to `results/` when they finish. A plan for trajectory analysis on the same data is in [`TRAJECTORY_WORKFLOW.md`](TRAJECTORY_WORKFLOW.md).

---

## Contents
```
versions2_ai/
├── README.md                  # this report
├── TRAJECTORY_WORKFLOW.md     # planned trajectory / pseudotime analysis
├── run_all.sh                 # runs steps 1..7 (bash run_all.sh [first] [last])
├── environment.yml            # conda environment (R 4.4, Seurat 5.5.1, ...)
├── scripts/
│   ├── config.R               # paths, sample sheet, all parameters, seed = 42
│   ├── 01_load_qc.R           # Read10X, QC metrics, filtering, QC plots
│   ├── 02_doublets.R          # scDblFinder per sample
│   ├── 03_soupx_sctransform.R # SoupX ambient-RNA correction, SCTransform
│   ├── 04_integrate_cluster.R # CCA integration, PCA, UMAP, clustering
│   ├── integrate_lowmem.R     # memory-efficient IntegrateData (same output)
│   ├── 05_annotate.R          # SingleR + conserved markers + marker scoring
│   ├── 06_celltype_deg.R      # composition + PDAC vs NOR DEG per cell type
│   └── 07_global_deg_enrichment.R  # global DEG, volcano, GO / KEGG
└── results/
    ├── tables/                # CSV outputs
    ├── figures/               # PNG outputs
    └── logs/sessionInfo.txt   # exact package versions
```

## How to run
```bash
conda env create -p ~/envs/seurat_repro -f environment.yml
export PDAC_DATA_DIR=/path/to/cellranger_outputs   # pdac_filtered/, adac_filtered/, pdac_raw/, adac_raw/
bash run_all.sh          # all steps
bash run_all.sh 4 7      # resume from step 4
```
- Every random step uses `set.seed(42)`.
- Large intermediate objects go to `objects/`, which is git-ignored.
- Each step writes a log to `results/logs/`.

---

## Data
- **GEO:** GSE212966 · **SRA:** PRJNA878527
- **Samples:** 20 10x Genomics 3' v3 libraries: 10 PDAC tumours (`PDAC_I`–`PDAC_X`) and 10 adjacent normal pancreas samples (`NOR_I`–`NOR_X`).
- **Input:** Cell Ranger 8.0.1 output (GRCh38-2024-A). Both filtered and raw matrices are used; the raw ones are needed by SoupX.

## Methods
| Step | Tool | Settings |
|---|---|---|
| Object creation | Seurat `CreateSeuratObject` | `min.cells = 3`, `min.features = 200` |
| Cell QC | `subset()` | `nFeature_RNA < 5000`, `nCount_RNA < 10000`, `percent.mt < 25` (`^MT-`) |
| Gene QC | — | keep genes detected in ≥ 10 cells |
| Doublets | scDblFinder 1.23.4 | per sample, default expected rate; cells are **flagged** (`scDblFinder.class`), not dropped |
| Ambient RNA | SoupX 1.6.2 | quick per-sample clustering (LogNormalize, 2000 HVGs, PCs 1:20, res 0.5) → `autoEstCont` → `adjustCounts(roundToInt = TRUE)` |
| Normalisation | SCTransform (glmGamPoi) | per sample, on SoupX-corrected counts |
| Integration | Seurat CCA | `SelectIntegrationFeatures` (2000) → `FindIntegrationAnchors` (CCA) → `IntegrateData` |
| Clustering | Seurat | PCA 50, UMAP / neighbours on PCs 1:30, Louvain resolution 0.1 |
| Annotation | SingleR 2.8 + celldex HPCA; `FindConservedMarkers` | marker-set module scores; the full score table is saved |
| DEG | `FindMarkers` (Wilcoxon, presto) | PDAC vs NOR within each cell type and globally |
| Enrichment | clusterProfiler 4.14 | GO BP + KEGG, BH-adjusted |

### Engineering note
CCA integration of 20 samples (190 sample pairs, 1.66 M anchors) ran out of memory in `IntegrateData` on a 12 GB machine. [`scripts/integrate_lowmem.R`](scripts/integrate_lowmem.R) is a drop-in version of Seurat's integration matrix step that works on chunks of genes instead of all genes at once. On a test set its output was identical to stock Seurat (maximum absolute difference 0), so integration now fits in 12 GB without changing the result.

---

## Results (steps 1–3)

### 1. Quality control
Tables: [`01_qc_summary.csv`](results/tables/01_qc_summary.csv).

| | Barcodes (Cell Ranger) | After `min.features = 200` | **After QC** |
|---|---|---|---|
| PDAC (10) | 55,623 | 55,242 | **42,573** |
| Normal (10) | 48,722 | 48,067 | **38,109** |
| **Total** | 104,345 | 103,309 | **80,682** |

- **Cells removed:** QC removed 21.9 % of cells overall, ranging from 0.1 % to 39.9 % per sample.
- **What drove removal:** all three filters are upper limits, so the removed cells (red in the scatter plot) are mainly those above 10,000 UMIs or 5,000 genes.
- **Low-depth samples:** `NOR_IX` and `NOR_X` are much shallower than the rest (median 849 and 933 UMIs, 512 and 550 genes per cell), so almost none of their cells reach the upper limits (0.1–0.2 % removed). `NOR_VIII` is also lightly affected (4.4 %). These three samples should be watched in integration and clustering, because low depth alone can create clusters.
- **Mitochondrial content:** median mitochondrial fraction is 3.2–6.5 % in every sample, so there is no sign of a badly stressed sample.

| Before filtering | After filtering |
|---|---|
| ![QC before](results/figures/01_qc_violin_before.png) | ![QC after](results/figures/01_qc_violin_after.png) |

![nCount vs nFeature, red = removed](results/figures/01_qc_scatter.png)

### 2. Doublets (scDblFinder)
Table: [`02_doublet_summary.csv`](results/tables/02_doublet_summary.csv).

- **Overall:** 4,763 of 80,682 cells (5.9 %) are called doublets, leaving 75,919 singlets.
- **By sample:** doublet rates range from 4.1 % to 7.2 % and rise with the number of cells recovered, as expected for droplet data. Samples with about 6,000 cells (`PDAC_I`, `PDAC_II`, `NOR_VIII`–`NOR_X`) have 6.8–7.2 %; samples with about 2,500–2,800 cells have 4.1–4.4 %.
- **How they are handled:** doublets are kept as a metadata flag so that later steps can be run with and without them.

### 3. Ambient RNA (SoupX)
Table: [`03_soupx_contamination.csv`](results/tables/03_soupx_contamination.csv).

- **Contamination estimate:** SoupX estimated low ambient contamination in every sample. The estimated contamination fraction (ρ) is 0.010–0.032, median 0.014.
- **UMIs removed:** 1.0–3.2 % of UMIs per sample.
- **Highest:** `PDAC_V` (3.2 %) and `NOR_II` (3.1 %).
- **Takeaway:** ambient RNA is a minor issue in this dataset; the correction is a light clean-up rather than a large change to the counts.

---

## Results (steps 4–7)
*Pending: the pipeline is running. This section will show:*
- the integrated UMAP and cluster sizes
- the annotated cell types and their PDAC vs normal proportions
- the per-cell-type DEG tables
- the global volcano plot and GO / KEGG enrichment

## Software
- **Environment:** R 4.4.3, Seurat 5.5.1, SeuratObject 5.4.0, SoupX 1.6.2, scDblFinder 1.23.4, SingleR 2.8.0, celldex 1.16.0, clusterProfiler 4.14.0, glmGamPoi 1.18.0, presto 1.1.0.
- **Full list:** [`results/logs/sessionInfo.txt`](results/logs/sessionInfo.txt).
