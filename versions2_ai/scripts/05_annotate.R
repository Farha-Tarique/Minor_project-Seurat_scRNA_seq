## 05 - Cell-type annotation
## Mirrors seuratv3_scRNA-seq.Rmd:
##   * SingleR with celldex::HumanPrimaryCellAtlasData (label.main)
##   * FindConservedMarkers per cluster (grouping.var = condition), top-marker DotPlot
##   * manual RenameIdents to 16 cell types
## Cluster numbers from a re-run do not match the original numbering, so the
## manual step is made explicit: each cluster gets the cell type whose marker
## set (genes the original analysis used to name that type, see
## MARKER_SETS below) has the highest average module score. The full score
## table is written out so every call can be checked.
source("scripts/config.R")
suppressPackageStartupMessages({
  library(SingleR)
  library(celldex)
  library(SingleCellExperiment)
})

obj <- readRDS(file.path(OBJ_DIR, "04_integrated.rds"))
DefaultAssay(obj) <- "RNA"
Idents(obj) <- "seurat_clusters"

## ---- SingleR (HPCA, label.main) ------------------------------------------
log_msg("SingleR (HPCA main labels)")
ref <- celldex::HumanPrimaryCellAtlasData()
pred <- SingleR(test = LayerData(obj, assay = "RNA", layer = "data"), ref = ref,
                labels = ref$label.main, clusters = NULL)
obj$SingleR_label <- pred$pruned.labels
sr_tab <- as.data.frame.matrix(table(obj$seurat_clusters, obj$SingleR_label))
write.csv(sr_tab, file.path(TAB_DIR, "05_SingleR_labels_per_cluster.csv"))
sr_major <- apply(sr_tab, 1, function(r) names(r)[which.max(r)])
sr_frac <- apply(sr_tab, 1, function(r) round(max(r) / sum(r), 2))
top_sr <- names(sort(table(obj$SingleR_label), decreasing = TRUE))[1:10]
save_plot(DimPlot(subset(obj, SingleR_label %in% top_sr), group.by = "SingleR_label",
                  split.by = "condition", raster = TRUE) + ggtitle("SingleR (HPCA), top 10 labels"),
          "05_umap_SingleR_top10.png", width = 15, height = 6.5)

## ---- Conserved markers per cluster -----------------------------------
log_msg("FindConservedMarkers per cluster")
cons <- list()
for (cl in levels(obj$seurat_clusters)) {
  m <- tryCatch(FindConservedMarkers(obj, ident.1 = cl, grouping.var = "condition",
                                     only.pos = TRUE, verbose = FALSE),
                error = function(e) { message("  cluster ", cl, ": ", conditionMessage(e)); NULL })
  if (is.null(m) || nrow(m) == 0) next
  m$gene <- rownames(m); m$cluster <- cl
  cons[[cl]] <- head(m[order(m$max_pval, -m$PDAC_avg_log2FC), ], 100)
}
cons_tab <- bind_rows(cons)
write.csv(cons_tab, file.path(TAB_DIR, "05_conserved_markers_top100_per_cluster.csv"), row.names = FALSE)

## FindAllMarkers top 10 per cluster (format of Table/Top_10_deg_from_each_clusters.xlsx)
log_msg("FindAllMarkers")
allm <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
write.csv(allm, file.path(TAB_DIR, "05_all_markers_per_cluster.csv"), row.names = FALSE)
top10 <- allm %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10, with_ties = FALSE) %>% ungroup()
write.csv(top10, file.path(TAB_DIR, "05_top10_markers_per_cluster.csv"), row.names = FALSE)

## ---- Marker-set scoring (explicit version of the manual annotation) -----
## Marker genes are those the original analysis plotted / reported for each type
## (VlnPlot/DotPlot calls and Top_10_deg_from_each_clusters.xlsx), plus a few
## canonical genes so each set has >= 5 members.
MARKER_SETS <- list(
  "CD8T cell"        = c("CD8A", "CD8B", "GZMK", "CRTAM", "NELL2", "CD3E"),
  "naive B cell"     = c("MS4A1", "BANK1", "FCER2", "CD79A", "LINC00926", "CR2"),
  "Epithelial cell"  = c("KRT18", "KRT8", "EPCAM", "CFTR", "KRT19", "MYO5B"),
  "Fibroblast cell"  = c("LUM", "DCN", "COL1A1", "COL3A1", "PDGFRA", "SFRP2"),
  "SMC"              = c("RGS5", "HIGD1B", "NDUFA4L2", "CSPG4", "ACTA2", "NOTCH3"),
  "Macrophages"      = c("C1QA", "C1QB", "C1QC", "CD163", "APOE", "MARCO"),
  "t-reg"            = c("FOXP3", "CTLA4", "TNFRSF4", "TNFRSF18", "IL2RA", "RTKN2"),
  "Endothelial cell" = c("PECAM1", "CDH5", "CLDN5", "EMCN", "VWF", "TEK"),
  "Neutrophil"       = c("FCGR3B", "CXCR2", "S100A8", "AQP9", "FPR1", "CXCR1"),
  "CD4T cell"        = c("CD4", "IL7R", "THEMIS", "SLAMF6", "CD40LG", "KLRG1"),
  "NK cell"          = c("GNLY", "NKG7", "KLRF1", "FGFBP2", "NCR1", "PRF1"),
  "Basophil cell"    = c("TPSB2", "TPSAB1", "CPA3", "KIT", "MS4A2", "HDC"),
  "Oligodendrocytes cell" = c("S100B", "PLP1", "CDH19", "SOX10", "NRXN3", "GPM6B"),
  "B cell"           = c("RGS13", "AICDA", "TCL1A", "CD22", "ELL3", "IRF8"),
  "naive T cell"     = c("IL4I1", "IL23R", "LINC00299", "KRT86", "TOX2", "RORC"),
  "Endocrine cell"   = c("CHGA", "CHGB", "SCG5", "PCSK1N", "TTR", "SCGN"),
  ## not in the original 16 labels; scored so that clusters that fit them
  ## better are visible rather than forced into an original label
  "Plasma cell"      = c("JCHAIN", "MZB1", "IGHA1", "DERL3", "IGKC", "XBP1"),
  "Acinar cell"      = c("PRSS1", "CPA1", "CELA3A", "CTRB2", "PNLIP", "CPB1")
)
MARKER_SETS <- lapply(MARKER_SETS, intersect, rownames(obj))
obj <- AddModuleScore(obj, features = MARKER_SETS, name = "ms_", seed = SEED)
sc_cols <- paste0("ms_", seq_along(MARKER_SETS))
score <- obj@meta.data %>% group_by(cluster = seurat_clusters) %>%
  summarise(across(all_of(sc_cols), mean), n = n(), .groups = "drop")
colnames(score)[match(sc_cols, colnames(score))] <- names(MARKER_SETS)
smat <- as.matrix(score[, names(MARKER_SETS)])
best <- apply(smat, 1, function(r) names(r)[order(-r)][1])
second <- apply(smat, 1, function(r) names(r)[order(-r)][2])
margin <- apply(smat, 1, function(r) { s <- sort(r, decreasing = TRUE); round(s[1] - s[2], 3) })
ann <- data.frame(cluster = score$cluster, n_cells = score$n,
                  celltype = best, best_score = round(apply(smat, 1, max), 3),
                  runner_up = second, margin = margin,
                  SingleR_majority = sr_major[as.character(score$cluster)],
                  SingleR_majority_frac = sr_frac[as.character(score$cluster)],
                  top_conserved_markers = sapply(as.character(score$cluster), function(cl)
                    paste(head(cons_tab$gene[cons_tab$cluster == cl], 8), collapse = ", ")))
write.csv(ann, file.path(TAB_DIR, "05_cluster_annotation.csv"), row.names = FALSE)
write.csv(cbind(cluster = score$cluster, round(smat, 3)),
          file.path(TAB_DIR, "05_marker_set_scores_per_cluster.csv"), row.names = FALSE)
print(ann[, 1:8])
obj@meta.data[, sc_cols] <- NULL

label_order <- intersect(names(MARKER_SETS), unique(ann$celltype))
obj$celltype <- factor(ann$celltype[match(obj$seurat_clusters, ann$cluster)], levels = label_order)
Idents(obj) <- "celltype"

## ---- Figures -----------------------------------------------------------
save_plot(DimPlot(obj, reduction = "umap", label = TRUE, repel = TRUE, raster = TRUE) + NoLegend() +
            ggtitle("Annotated cell types"), "05_umap_celltypes.png", width = 9, height = 8)
save_plot(DimPlot(obj, reduction = "umap", split.by = "condition", label = TRUE, repel = TRUE,
                  raster = TRUE, label.size = 3) + NoLegend(),
          "05_umap_celltypes_split_condition.png", width = 16, height = 8)
canon <- unique(unlist(lapply(MARKER_SETS[label_order], head, 3)))
save_plot(DotPlot(obj, features = canon, group.by = "seurat_clusters") + RotatedAxis() +
            ggtitle("Marker genes by cluster"), "05_dotplot_markers_by_cluster.png", width = 18, height = 7)
save_plot(DotPlot(obj, features = canon) + RotatedAxis() + ggtitle("Marker genes by cell type"),
          "05_dotplot_markers_by_celltype.png", width = 18, height = 7)
top3 <- unique(unlist(lapply(split(cons_tab$gene, cons_tab$cluster), head, 3)))
save_plot(DotPlot(obj, features = top3, group.by = "seurat_clusters") + RotatedAxis() +
            ggtitle("Top 3 conserved markers per cluster"), "05_dotplot_top3_conserved.png",
          width = 16, height = 7)
save_plot(VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0,
                  ncol = 1), "05_qc_violin_by_celltype.png", width = 12, height = 10)

saveRDS(obj, file.path(OBJ_DIR, "05_annotated.rds"))
log_msg("Done: objects/05_annotated.rds")
