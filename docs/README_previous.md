# 🧬 Unveiling Regulatory Genes in Pancreatic Cancer Through Single-Cell RNA Sequencing

![R](https://img.shields.io/badge/R-4.3-276DC3?logo=r)
![Seurat](https://img.shields.io/badge/Seurat-v4%20%2F%20v5-blue)
![Dataset](https://img.shields.io/badge/GEO-GSE212966-lightgrey)

---

## 📑 Contents
- [Project Overview](#-project-overview)
- [Repository Structure](#-repository-structure)
- [Samples](#-samples)
- [Step‑wise Workflow](#️-stepwise-workflow)
- [Cell‑type Annotation](#️-celltype-annotation)
- [Results Summary](#-results-summary)
- [Key Figures](#-key-figures)
- [How to Reproduce](#-how-to-reproduce)
- [Tools & Dependencies](#️-tools--dependencies)
- [Known Issues & Notes](#-known-issues--notes)
- [Data](#data)

---

## 📖 Project Overview
Pancreatic ductal adenocarcinoma (PDAC) is one of the most lethal cancers, with poor survival rates due to late detection and therapy resistance.  
This project leverages **single‑cell RNA sequencing (scRNA‑seq)** to dissect the **tumor immune microenvironment (TIME)** and identify **regulatory genes** driving PDAC progression.

- **Dataset:** GSE212966 (GEO) and PRJNA878527 (ENA/SRA: SRP396295)  
- **Cells analyzed:** 80,682 (42,573 PDAC vs 38,109 normal)  
- **Clusters identified:** 16 distinct cell populations via UMAP  
- **Key findings:** Dysregulated immune landscape, enrichment of NF‑κB, AGE‑RAGE, collagen metabolism, osteoclast differentiation pathways.

---

## 📂 Repository Structure
```
├── README.md                    # Documentation (this file)
├── seuratv3_scRNA-seq.Rmd       # Full analysis (Seurat v3/v4 API): load → QC → SoupX → SCT → integration
│                                #   → clustering → FindConservedMarkers → annotation → DEG → GO/KEGG
├── Seuratv5_scrna-seq.Rmd       # Updated analysis for Seurat v5 (adds scDblFinder, per-sample QC plots,
│                                #   SingleR annotation with celldex HumanPrimaryCellAtlasData)
├── Plots/                       # Figures generated during the analysis (index: Plots/README.md)
├── Table/                       # Summary tables: alignment, QC, cells per cluster, top DEGs
│                                #   (index: Table/README.md)
└── versions2_ai/                # Scripted re-analysis built with Claude Code (AI agent) + trajectory plan
                                 #   (report: versions2_ai/README.md)
```
Raw FASTQ files and Cell Ranger matrices are **not** stored here; download them from SRA/GEO (see [Samples](#-samples)) or from the [Data](#data) link.

| File | What it is |
|---|---|
| [`seuratv3_scRNA-seq.Rmd`](seuratv3_scRNA-seq.Rmd) | Main analysis, written as one long R script (no `{r}` chunks), so run it line by line in RStudio. |
| [`Seuratv5_scrna-seq.Rmd`](Seuratv5_scrna-seq.Rmd) | R Markdown notebook updated for Seurat v5 layers. |
| [`Plots/`](Plots/) | 74 PNG figures, grouped by step in [`Plots/README.md`](Plots/README.md). |
| [`Table/`](Table/) | 4 Excel tables, described in [`Table/README.md`](Table/README.md). |
| [`versions2_ai/`](versions2_ai/) | Reproducible pipeline (scripts 01–07) run with Claude Code, its results report, and a [trajectory analysis plan](versions2_ai/TRAJECTORY_WORKFLOW.md). |

---

## 🧪 Samples
20 paired‑end 10x Genomics libraries (Single Cell 3' v3, 150 bp) from GSE212966:

| Condition | Object names in code | SRA runs |
|---|---|---|
| PDAC tumor (10) | `PDAC_I` … `PDAC_X` | SRR21491966, SRR21491967, SRR21491972, SRR21491975, SRR21491979, SRR21491982, SRR21491983, SRR21491984, SRR21491986, SRR21491987 |
| Adjacent normal (10) | `NOR_I` … `NOR_X` | SRR21491988, SRR21492001, SRR21492003, SRR21492004, SRR21492005, SRR21492006, SRR21492007, SRR21492008, SRR21492014, SRR21492015 |

Per‑sample alignment rates are in [`Table/Alignmen_result.xlsx`](Table/Alignmen_result.xlsx).

---

## ⚙️ Step‑wise Workflow

```mermaid
flowchart LR
  A["FASTQ<br/>SRA PRJNA878527"] --> B["Cell Ranger 8.0.1<br/>GRCh38-2024-A"]
  B --> C["QC filtering<br/>Seurat"]
  C --> D["SoupX<br/>ambient RNA"]
  D --> E["scDblFinder<br/>doublets"]
  E --> F["SCTransform"]
  F --> G["CCA integration<br/>PDAC + normal"]
  G --> H["PCA → UMAP<br/>clusters, res 0.1"]
  H --> I["Annotation<br/>FindConservedMarkers / SingleR"]
  I --> J["DEG<br/>FindMarkers"]
  J --> K["GO / KEGG<br/>clusterProfiler"]
```

### 1. 📥 Data Collection
- Download raw scRNA‑seq data from **ENA (PRJNA878527)** or **SRA (SRP396295)**.
- 20 paired‑end samples:  
  - 10 PDAC tumor samples  
  - 10 adjacent normal pancreatic tissue samples  

### 2. 🧩 Alignment & Mapping
- Tool: **Cell Ranger v8.0.1**
- Reference genome: **GRCh38‑2024‑A (10X Genomics)**
- Steps:
  - Demultiplex FASTQ files  
  - Filter low‑quality reads  
  - Extract cell barcodes & UMIs  
  - Align reads using **STAR**  
  - Generate raw & filtered gene‑cell matrices  

### 3. ✅ Quality Control
- Tool: **Seurat v4.3.0** (Seurat v5 in `Seuratv5_scrna-seq.Rmd`)
- Filters applied in the code:

  | Step | Parameter | Value in code |
  |---|---|---|
  | `CreateSeuratObject` | `min.features` / `min.cells` | ≥ 200 genes per cell / gene in ≥ 3 cells |
  | `subset()` | `nFeature_RNA` | < 5,000 genes per cell |
  | `subset()` | `nCount_RNA` | < 10,000 UMIs per cell |
  | `subset()` | `percent.mt` (`^MT-`) | < 25 % |
  | gene filter | genes detected | in ≥ 10 cells |

  > The previous README listed "<500 genes/cell removed" and "<1000 UMIs/cell removed". The scripts apply the values in the table above. Update whichever of the two is out of date.

- Doublet removal: **scDblFinder**  
- Ambient RNA correction: **SoupX**
- Cell and gene counts before and after QC for each sample: [`Table/Quality_control_result.xlsx`](Table/Quality_control_result.xlsx)

### 4. 🔄 Normalization
- Method: **SCTransform (sct)** in Seurat  
- Corrects for sequencing depth & technical noise.

### 5. 🔗 Integration
- Integrate datasets across conditions (PDAC vs normal) to minimize batch effects.  
- Seurat integration pipeline used: `SelectIntegrationFeatures` → `FindIntegrationAnchors` (CCA) → `IntegrateData`.

### 6. 🧭 Clustering & Annotation
- Dimensionality reduction: **PCA (50 PCs) → UMAP (dims 1:30)**  
- `FindNeighbors(dims = 1:30)` + `FindClusters(resolution = 0.1)` → 16 clusters identified.  
- Annotation via **FindConservedMarkers** (`grouping.var = "orig.ident"`) + literature references. The v5 notebook also runs **SingleR** (celldex Human Primary Cell Atlas) as a cross‑check.  
- Cell types: macrophages, CD8 T cells, fibroblasts, neutrophils, epithelial cells, etc. (full list [below](#️-celltype-annotation)).

### 7. 📊 Differential Gene Expression (DEG)
- Tool: **Seurat FindMarkers**  
- Compared PDAC vs normal within each cluster.  
- Top 20 DEGs per cluster identified (top markers per cluster are in [`Table/Top_10_deg_from_each_clusters.xlsx`](Table/Top_10_deg_from_each_clusters.xlsx)).

### 8. 📈 Enrichment Analysis
- Tool: **clusterProfiler (R)** with `org.Hs.eg.db` (BH‑adjusted, q < 0.05)  
- Analyses performed:
  - **GO enrichment** → ECM organization, collagen biosynthesis, digestion.  
  - **KEGG pathways** → NF‑κB, AGE‑RAGE, IL‑17 signaling, osteoclast differentiation.  

---

## 🏷️ Cell‑type Annotation
Final labels given to the 16 clusters in `seuratv3_scRNA-seq.Rmd`:

| Cluster | Cell type | Cluster | Cell type |
|---|---|---|---|
| 0 | CD8⁺ T cell | 8 | Neutrophil |
| 1 | Naive B cell | 9 | CD4⁺ T cell |
| 2 | Epithelial cell | 10 | NK cell |
| 3 | Fibroblast | 11 | Basophil |
| 4 | Smooth muscle cell (SMC) | 12 | Oligodendrocyte cell |
| 5 | Macrophage | 13 | B cell |
| 6 | Regulatory T cell (Treg) | 14 | Naive T cell |
| 7 | Endothelial cell | 15 | Endocrine cell |

Cells per cluster and condition: [`Table/Cell_per_clusters.xlsx`](Table/Cell_per_clusters.xlsx).

---

## 🧾 Results Summary
- **Immune dysregulation:** ↑ macrophages, CD8 T cells, fibroblasts, neutrophils in PDAC.  
- **Loss of exocrine function:** ↓ pancreatic secretion pathways.  
- **Inflammatory signaling:** NF‑κB & AGE‑RAGE activation.  
- **Structural remodeling:** Collagen metabolism, cytoskeleton changes.  
- **Potential therapeutic insights:** TIME profiling may guide immunotherapy combinations.

---

## 📊 Key Figures
- **UMAP plots:** 16 clusters annotated (PDAC vs normal).  
- **Violin plots:** Marker gene expression per cluster.  
- **Bar plots:** DEGs & enriched pathways.  
- **Tables:** Cell counts per type (PDAC vs normal).

| Annotated UMAP (PDAC + normal) | After integration |
|---|---|
| <img src="Plots/allanottatedboth%20with%20label.png" width="420"> | <img src="Plots/after%20integration.png" width="420"> |

All 74 figures, grouped by step: [`Plots/README.md`](Plots/README.md).

---

## 🔁 How to Reproduce
1. **Get the data.** Download the FASTQs for the 20 runs above (e.g. `prefetch` + `fasterq-dump` from SRA Toolkit) and run `cellranger count` against `refdata-gex-GRCh38-2024-A`. Or use the processed files from the [Data](#data) link.
2. **Arrange the matrices** the way `Seuratv5_scrna-seq.Rmd` expects:
   ```
   pdac_filtered/SRR21491966_filtered_feature_bc_matrix/filtered_feature_bc_matrix/
   ...
   adac_filtered/SRR21491988_filtered_feature_bc_matrix/filtered_feature_bc_matrix/
   ...
   ```
   `seuratv3_scRNA-seq.Rmd` uses the placeholder path `filtered_feature_bc_matrix` for every sample. Point each `Read10X()` call at the right folder before running it.
3. **Install the R packages** (R ≥ 4.3):
   ```r
   install.packages(c("Seurat", "SoupX", "tidyverse", "patchwork", "pheatmap", "metap"))
   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
   BiocManager::install(c("scDblFinder", "scater", "SingleCellExperiment", "BiocParallel",
                          "SingleR", "celldex", "clusterProfiler", "org.Hs.eg.db", "multtest"))
   ```
4. **Run** `Seuratv5_scrna-seq.Rmd` chunk by chunk in RStudio. CCA integration of all 20 samples needs a lot of memory (more than 32 GB is recommended).
5. **Record package versions** with `sessionInfo()` at the end of the run.

---

## 🛠️ Tools & Dependencies
- **Cell Ranger v8.0.1**  
- **R v4.3.0**  
  - Seurat  
  - scDblFinder  
  - SoupX  
  - clusterProfiler  
  - SingleR + celldex (v5 notebook)  
  - org.Hs.eg.db, scater, SingleCellExperiment, tidyverse, patchwork  
- **STAR aligner** (via Cell Ranger)

---

## 📝 Known Issues & Notes
These came up while reviewing the code. The scripts themselves have not been changed.
- **The doublet step keeps the doublets.** In `Seuratv5_scrna-seq.Rmd` (line 512) the scDblFinder loop runs `subset(seu, subset = scDblFinder.class == "doublet")` under the comment "Keep only doublets". To remove doublets, this should be `== "singlet"`.
- **Copy‑paste slip in the DEG tables.** In `seuratv3_scRNA-seq.Rmd` (line 1960), `top10_deg_cluster2` is built from `cluster3_deg[order(cluster2_deg$p_val_adj), ]`. It should use `cluster2_deg` in both places.
- **QC thresholds.** The old README text and the code disagree; see [Quality Control](#3--quality-control).
- **`seuratv3_scRNA-seq.Rmd` is a plain R script** with an `.Rmd` extension, so knitting it produces no output.
- **No random seed.** Calling `set.seed()` before PCA/UMAP/clustering would keep cluster numbers the same between runs.
- **Plot file names.** Some figures have names that do not say what they show (e.g. `222.png`, `f.png`). They are kept as they are so existing links still work. Captions can be added in [`Plots/README.md`](Plots/README.md).

---
---
<img width="1583" height="794" alt="image" src="https://github.com/user-attachments/assets/3172485f-f742-4c11-a67d-53fb906449ed" />

## Data
https://drive.google.com/drive/folders/1FfARQs2JpvkAPfkEPHmyhWxOK9rz-hI8?usp=sharing
