# Tables

Summary tables from the analysis (Excel). File names are kept as uploaded.

| File | Contents |
|---|---|
| [`Alignmen_result.xlsx`](Alignmen_result.xlsx) | One row per sample (20): SRA run ID, sample type (diseased/normal), read length (150 bp), 10x chemistry (Single Cell 3' v3), read type and Cell Ranger alignment rate. |
| [`Quality_control_result.xlsx`](Quality_control_result.xlsx) | Cell and gene counts per sample, before and after QC filtering. |
| [`Cell_per_clusters.xlsx`](Cell_per_clusters.xlsx) | Number of cells in each cluster / cell type, split by condition (PDAC vs normal). |
| [`Top_10_deg_from_each_clusters.xlsx`](Top_10_deg_from_each_clusters.xlsx) | Top marker genes per cluster from Seurat (`p_val`, `avg_log2FC`, `pct.1`, `pct.2`, `p_val_adj`, `cluster`, `gene`). |
