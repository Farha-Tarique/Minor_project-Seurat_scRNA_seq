# PDAC vs adjacent-normal pancreas scRNA-seq with Seurat (GSE212966)

![status](https://img.shields.io/badge/status-research%20project%20%7C%20scripted%20rerun%20in%20progress-orange)
![R](https://img.shields.io/badge/R-4.3%20%7C%204.4-276DC3?logo=r)
![Seurat](https://img.shields.io/badge/Seurat-v4%20%2F%20v5.5.1-blue)
![Dataset](https://img.shields.io/badge/GEO-GSE212966-lightgrey)

This project analyses 20 10x Genomics single-cell RNA-seq libraries (10 pancreatic ductal adenocarcinoma tumours, 10 adjacent normal pancreas) from GSE212966. It characterises the tumour immune microenvironment and finds genes and pathways that differ between PDAC and normal tissue within each cell type. The repository has the original analysis notebooks (Seurat v4 and v5) and `versions2_ai/`, a scripted, seeded re-run of the same workflow with a pinned conda environment. In that re-run, steps 1–3 are complete and steps 4–7 are pending.

---

## 1. Status at a glance

| Component | What it is | Status |
|---|---|---|
| `seuratv3_scRNA-seq.Rmd` | original full analysis (Seurat v3/v4 API) | complete; source of the published figures and tables |
| `Seuratv5_scrna-seq.Rmd` | update for Seurat v5 (adds scDblFinder, SingleR) | complete; see [Known issues](#8-known-issues-and-limitations) |
| `versions2_ai/` steps 1–3 (QC, doublets, SoupX + SCTransform) | scripted re-run, `set.seed(42)` | ✅ done, results committed |
| `versions2_ai/` steps 4–7 (integration, annotation, DEG, enrichment) | scripted re-run | ⏳ `[TODO: commit results/tables and figures for steps 4–7 and fill §7]` |

---

## 2. Workflow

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

| # | Stage | Tool | Settings (from the code) | Key output |
|---|---|---|---|---|
| 0 | Alignment and counting | Cell Ranger 8.0.1 (STAR), `refdata-gex-GRCh38-2024-A` | default | filtered + raw feature-barcode matrices |
| 1 | Object creation and QC | Seurat | `min.cells = 3`, `min.features = 200`; keep `nFeature_RNA < 5000`, `nCount_RNA < 10000`, `percent.mt < 25` (`^MT-`); genes in ≥ 10 cells | `01_qc_summary.csv`, QC violins |
| 2 | Doublets | scDblFinder | per sample, default expected rate; **flagged, not removed** in `versions2_ai` | `02_doublet_summary.csv` |
| 3 | Ambient RNA + normalisation | SoupX → SCTransform (glmGamPoi) | per-sample quick clustering → `autoEstCont` → `adjustCounts(roundToInt = TRUE)` | `03_soupx_contamination.csv` |
| 4 | Integration and clustering | Seurat CCA | 2000 features; `FindIntegrationAnchors` (CCA) → `IntegrateData`; PCA 50, UMAP/neighbours on PCs 1:30, resolution 0.1 | integrated object, UMAPs |
| 5 | Annotation | `FindConservedMarkers` (`grouping.var = "orig.ident"`) + literature; SingleR + celldex HPCA (v5 / `versions2_ai`) | – | cluster → cell-type labels |
| 6 | Differential expression | `FindMarkers` (Wilcoxon; presto in `versions2_ai`) | PDAC vs normal within each cell type, and globally | DEG tables |
| 7 | Enrichment | clusterProfiler + org.Hs.eg.db | GO BP, KEGG; BH-adjusted (q < 0.05 in the original) | enrichment tables / plots |

---

## 3. Key features

- **Paired design across conditions:** the same pipeline is applied to 10 tumour and 10 adjacent-normal libraries, with CCA integration across all 20.
- **Ambient-RNA and doublet handling** (SoupX, scDblFinder) before normalisation.
- **Two annotation lines of evidence:** conserved markers across samples, plus a SingleR reference-based cross-check.
- **Scripted re-run (`versions2_ai/`):** one config file (`scripts/config.R`) holds every parameter and the sample sheet. `run_all.sh [first] [last]` resumes from any step, each step writes a log, and `sessionInfo.txt` records the package versions.
- **Memory-bounded integration:** `scripts/integrate_lowmem.R` runs Seurat's integration matrix step in gene chunks. It let 20-sample CCA integration (190 sample pairs, about 1.66 M anchors) fit in 12 GB RAM, and on a test set its output was identical to stock Seurat (maximum absolute difference 0).

---

## 4. Repository structure

```
Minor_project-Seurat_scRNA_seq/
├── README.md
├── seuratv3_scRNA-seq.Rmd       original analysis (Seurat v3/v4 API), plain R script with .Rmd extension
├── Seuratv5_scrna-seq.Rmd       Seurat v5 notebook (scDblFinder, SingleR)
├── Plots/                       74 figures, indexed by stage in Plots/README.md
├── Table/                       Alignmen_result.xlsx, Quality_control_result.xlsx,
│                                Cell_per_clusters.xlsx, Top_10_deg_from_each_clusters.xlsx (Table/README.md)
└── versions2_ai/                scripted, seeded re-run
    ├── README.md                run report
    ├── TRAJECTORY_WORKFLOW.md   planned trajectory analysis
    ├── environment.yml          conda env (R 4.4, Seurat 5.5.1, …)
    ├── run_all.sh
    ├── scripts/                 config.R, 01_load_qc.R … 07_global_deg_enrichment.R, integrate_lowmem.R
    └── results/                 tables/, figures/, logs/sessionInfo.txt
```

Raw FASTQ, Cell Ranger matrices and `.rds` objects are not stored here (`.gitignore`). Processed files: [Google Drive folder](https://drive.google.com/drive/folders/1FfARQs2JpvkAPfkEPHmyhWxOK9rz-hI8?usp=sharing).

---

## 5. Requirements and installation

**Scripted re-run (recommended):**
```bash
conda env create -p ~/envs/seurat_repro -f versions2_ai/environment.yml
PATH=~/envs/seurat_repro/bin:$PATH Rscript -e 'remotes::install_github("immunogenomics/presto")'
```
Resolved versions: R 4.4.3, Seurat 5.5.1, SeuratObject 5.4.0, SoupX 1.6.2, scDblFinder 1.23.4, SingleR 2.8.0, celldex 1.16.0, clusterProfiler 4.14.0, glmGamPoi 1.18.0, presto 1.1.0 (full list: `versions2_ai/results/logs/sessionInfo.txt`).

**Original notebooks** (R ≥ 4.3):
```r
install.packages(c("Seurat", "SoupX", "tidyverse", "patchwork", "pheatmap", "metap"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("scDblFinder", "scater", "SingleCellExperiment", "BiocParallel",
                       "SingleR", "celldex", "clusterProfiler", "org.Hs.eg.db", "multtest"))
```

**Upstream:** SRA Toolkit (`prefetch`, `fasterq-dump`), Cell Ranger 8.0.1, `refdata-gex-GRCh38-2024-A`.
**Resources:** CCA integration of all 20 samples is the memory bottleneck. The original notebooks need more than 32 GB (recommended), while `versions2_ai` with `integrate_lowmem.R` ran in 12 GB. No HPC scheduler scripts are provided. `[TODO: add wall-clock time per step from results/logs]`

---

## 6. Quick start / usage

**Input layout** (Cell Ranger output; both filtered and raw matrices are needed for SoupX):
```
$PDAC_DATA_DIR/
├── pdac_filtered/SRR21491966_filtered_feature_bc_matrix/filtered_feature_bc_matrix/
├── adac_filtered/SRR21491988_filtered_feature_bc_matrix/filtered_feature_bc_matrix/
├── pdac_raw/SRR21491966_raw_feature_bc_matrix/
└── adac_raw/...
```

```bash
cd versions2_ai
export PDAC_DATA_DIR=/path/to/cellranger_outputs
bash run_all.sh          # steps 1–7
bash run_all.sh 4 7      # resume from step 4
PDAC_TEST_SAMPLES="PDAC_I,NOR_I" bash run_all.sh 1 3    # quick test on two samples
```

**Samples** (10x Single Cell 3′ v3, paired-end 150 bp):

| Condition | Object names | SRA runs |
|---|---|---|
| PDAC tumour (10) | `PDAC_I` … `PDAC_X` | SRR21491966, SRR21491967, SRR21491972, SRR21491975, SRR21491979, SRR21491982, SRR21491983, SRR21491984, SRR21491986, SRR21491987 |
| Adjacent normal (10) | `NOR_I` … `NOR_X` | SRR21491988, SRR21492001, SRR21492003, SRR21492004, SRR21492005, SRR21492006, SRR21492007, SRR21492008, SRR21492014, SRR21492015 |

For the original notebooks, run `Seuratv5_scrna-seq.Rmd` chunk by chunk in RStudio. `seuratv3_scRNA-seq.Rmd` uses the placeholder path `filtered_feature_bc_matrix` in every `Read10X()` call, so point each one at the right folder first.

---

## 7. Outputs, QC and results

### 7.1 Scripted re-run, steps 1–3 (`versions2_ai/results/`)

| | Barcodes (Cell Ranger) | After `min.features = 200` | After QC |
|---|---|---|---|
| PDAC (10) | 55,623 | 55,242 | **42,573** |
| Normal (10) | 48,722 | 48,067 | **38,109** |
| **Total** | 104,345 | 103,309 | **80,682** |

- QC removed 21.9 % of cells (0.1–39.9 % per sample). `NOR_IX` and `NOR_X` are very shallow (median 849 / 933 UMIs per cell), and `NOR_VIII` is lightly affected. Watch these three samples in clustering.
- Median mitochondrial fraction is 3.2–6.5 % in every sample.
- scDblFinder flags 4,763 cells (5.9 %; 4.1–7.2 % per sample), leaving 75,919 singlets.
- SoupX contamination fraction ρ = 0.010–0.032 (median 0.014), with 1.0–3.2 % of UMIs removed per sample.

### 7.2 Original analysis (notebooks; not yet reproduced by the scripted re-run)

- 16 clusters at resolution 0.1, annotated as:

| Cluster | Cell type | Cluster | Cell type |
|---|---|---|---|
| 0 | CD8⁺ T cell | 8 | Neutrophil |
| 1 | Naive B cell | 9 | CD4⁺ T cell |
| 2 | Epithelial cell | 10 | NK cell |
| 3 | Fibroblast | 11 | Basophil |
| 4 | Smooth muscle cell | 12 | Oligodendrocyte cell |
| 5 | Macrophage | 13 | B cell |
| 6 | Regulatory T cell | 14 | Naive T cell |
| 7 | Endothelial cell | 15 | Endocrine cell |

- Reported observations: higher proportions of macrophages, CD8 T cells, fibroblasts and neutrophils in PDAC, and lower exocrine/pancreatic-secretion pathways. GO terms were enriched for ECM organisation, collagen biosynthesis and digestion; KEGG pathways for NF-κB, AGE-RAGE, IL-17 signalling and osteoclast differentiation.
- These are descriptive results. Proportion differences were not tested with a sample-level model, and the DEGs come from cell-level Wilcoxon tests (see §8). `[TODO: add a sample-aware test (e.g. propeller / pseudobulk DESeq2) once steps 4–7 finish]`

| Annotated UMAP (PDAC + normal) | After integration |
|---|---|
| <img src="Plots/allanottatedboth%20with%20label.png" width="420"> | <img src="Plots/after%20integration.png" width="420"> |

All figures are indexed in [`Plots/README.md`](Plots/README.md) and all tables in [`Table/README.md`](Table/README.md).

---

## 8. Known issues and limitations

These were found during code review. The original scripts have not been changed.

- **The doublet step keeps the doublets.** In `Seuratv5_scrna-seq.Rmd` (line 512) the loop runs `subset(seu, subset = scDblFinder.class == "doublet")` under the comment "Keep only doublets". To remove doublets it should be `== "singlet"`. (`versions2_ai` flags doublets instead of subsetting.)
- **Copy-paste slip in the DEG tables.** In `seuratv3_scRNA-seq.Rmd` (line 1960), `top10_deg_cluster2` is built from `cluster3_deg[order(cluster2_deg$p_val_adj), ]`. Both should be `cluster2_deg`.
- **QC thresholds.** An earlier README listed "<500 genes/cell removed" and "<1000 UMIs/cell removed". The code applies the values in §2.
- **`seuratv3_scRNA-seq.Rmd` is a plain R script** with an `.Rmd` extension, so knitting it produces no output.
- **No random seed in the original notebooks**, so cluster numbers may change between runs. `versions2_ai` uses `set.seed(42)`.
- **Cell-level DE tests** treat cells as independent replicates, which inflates significance. Pseudobulk per sample would be more conservative.
- **Low-depth normal samples** (`NOR_VIII`–`NOR_X`) can create depth-driven clusters.
- **Plot file names** such as `222.png` and `f.png` don't say what the figure shows. They are kept so existing links work; captions belong in `Plots/README.md`.

---

## 9. Citation, acknowledgments and license

**Data:** GEO GSE212966; SRA PRJNA878527 / SRP396295. `[Verify: original publication of GSE212966 and its DOI]`
**Cite this repository:** `[TODO: CITATION.cff / Zenodo DOI]`. Tarique F. *PDAC vs adjacent-normal pancreas scRNA-seq with Seurat (GSE212966).* GitHub, 2026.
**Acknowledgments:** `versions2_ai/` was written and run with Claude Code (an AI coding agent) under the author's direction. The author chose the dataset, parameters and questions and reviewed the outputs. `[TODO: supervisor / institution for this minor project]`
**License:** `[TODO: add a LICENSE file]`

### [Verify] tool references
Cell Ranger (10x Genomics); Seurat v5 (Hao et al. 2024, Nat Biotechnol) [Verify DOI]; SCTransform (Hafemeister & Satija 2019, Genome Biol, doi:10.1186/s13059-019-1874-1) [Verify]; SoupX (Young & Behjati 2020, GigaScience, doi:10.1093/gigascience/giaa151) [Verify]; scDblFinder (Germain et al. 2021, F1000Research) [Verify DOI]; SingleR (Aran et al. 2019, Nat Immunol, doi:10.1038/s41590-018-0276-y) [Verify]; clusterProfiler 4.0 (Wu et al. 2021, The Innovation) [Verify DOI]; glmGamPoi (Ahlmann-Eltze & Huber 2021) [Verify]; presto [Verify].

---

*The previous version of this README is preserved verbatim in [`docs/README_previous.md`](docs/README_previous.md).*
