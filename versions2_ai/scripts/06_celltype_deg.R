## 06 - Cell composition and PDAC vs NOR DEGs within each annotated cell type
## Mirrors the "norpdac_celltype" section of seuratv3_scRNA-seq.Rmd:
##   FindMarkers(ident.1 = "PDAC_<type>", ident.2 = "NOR_<type>", only.pos = TRUE)
##   top 20 genes by avg_log2FC per cell type, bar / tile / heatmap / dot plots,
##   and the cell-count table (Cell_per_clusters.xlsx).
source("scripts/config.R")
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(patchwork)
})

obj <- readRDS(file.path(OBJ_DIR, "05_annotated.rds"))
DefaultAssay(obj) <- "RNA"
types <- levels(obj$celltype)

## ---- Cell counts per cell type and condition -----------------------------
counts <- as.data.frame.matrix(table(obj$celltype, obj$condition))
counts$celltype <- rownames(counts)
counts <- counts[, c("celltype", "PDAC", "NOR")]
counts$PDAC_pct <- round(100 * counts$PDAC / sum(counts$PDAC), 2)
counts$NOR_pct  <- round(100 * counts$NOR / sum(counts$NOR), 2)
counts$log2_ratio_pct <- round(log2((counts$PDAC_pct + 0.01) / (counts$NOR_pct + 0.01)), 2)
write.csv(counts, file.path(TAB_DIR, "06_cells_per_celltype_condition.csv"), row.names = FALSE)

## Per-sample proportions (lets condition differences be judged against
## patient-to-patient variation; the original reported pooled counts only)
ps <- obj@meta.data %>% count(sample, condition, celltype) %>%
  group_by(sample) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
write.csv(ps, file.path(TAB_DIR, "06_celltype_pct_per_sample.csv"), row.names = FALSE)
wt <- ps %>% tidyr::complete(tidyr::nesting(sample, condition), celltype, fill = list(n = 0, pct = 0)) %>%
  group_by(celltype) %>%
  summarise(median_pct_PDAC = median(pct[condition == "PDAC"]),
            median_pct_NOR = median(pct[condition == "NOR"]),
            wilcox_p = suppressWarnings(wilcox.test(pct ~ condition)$p.value), .groups = "drop") %>%
  mutate(wilcox_padj = p.adjust(wilcox_p, "BH"))
write.csv(wt, file.path(TAB_DIR, "06_celltype_composition_test.csv"), row.names = FALSE)

p_comp <- ggplot(ps %>% tidyr::complete(tidyr::nesting(sample, condition), celltype,
                                        fill = list(n = 0, pct = 0)),
                 aes(celltype, pct, fill = condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15), size = 0.8) +
  scale_fill_manual(values = c(NOR = "#4C9BE8", PDAC = "#E8704C")) +
  labs(title = "Cell-type proportion per sample", x = NULL, y = "% of sample's cells") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_comp, "06_celltype_proportions_per_sample.png", width = 12, height = 6)

p_bar <- ggplot(obj@meta.data, aes(condition, fill = celltype)) +
  geom_bar(position = "fill") + scale_y_continuous(labels = scales::percent) +
  labs(title = "Pooled cell-type composition", x = NULL, y = NULL) + theme_bw(base_size = 12)
save_plot(p_bar, "06_celltype_composition_pooled.png", width = 6, height = 7)

## ---- PDAC vs NOR within each cell type ----------------------------------
obj$cond_celltype <- paste(obj$condition, obj$celltype, sep = "_")
Idents(obj) <- "cond_celltype"
deg_list <- list()
for (ct in types) {
  n1 <- sum(obj$cond_celltype == paste0("PDAC_", ct))
  n2 <- sum(obj$cond_celltype == paste0("NOR_", ct))
  if (n1 < 3 || n2 < 3) { log_msg("skip ", ct, " (", n1, "/", n2, " cells)"); next }
  log_msg("DEG ", ct, ": PDAC ", n1, " vs NOR ", n2)
  d <- FindMarkers(obj, ident.1 = paste0("PDAC_", ct), ident.2 = paste0("NOR_", ct),
                   only.pos = FALSE, verbose = FALSE)
  d$gene <- rownames(d); d$celltype <- ct
  deg_list[[ct]] <- d
}
deg_all <- bind_rows(deg_list)
write.csv(deg_all, file.path(TAB_DIR, "06_DEG_PDAC_vs_NOR_per_celltype_all.csv"), row.names = FALSE)

## Original reported only.pos = TRUE -> genes higher in PDAC; top 20 by log2FC
top20 <- deg_all %>% filter(avg_log2FC > 0, p_val_adj < 0.05) %>%
  group_by(celltype) %>% slice_max(avg_log2FC, n = 20, with_ties = FALSE) %>% ungroup()
write.csv(top20, file.path(TAB_DIR, "06_top20_up_in_PDAC_per_celltype.csv"), row.names = FALSE)
top20_down <- deg_all %>% filter(avg_log2FC < 0, p_val_adj < 0.05) %>%
  group_by(celltype) %>% slice_min(avg_log2FC, n = 20, with_ties = FALSE) %>% ungroup()
write.csv(top20_down, file.path(TAB_DIR, "06_top20_down_in_PDAC_per_celltype.csv"), row.names = FALSE)

n_deg <- deg_all %>% filter(p_val_adj < 0.05, abs(avg_log2FC) > 1) %>%
  count(celltype, dir = ifelse(avg_log2FC > 0, "up_in_PDAC", "down_in_PDAC")) %>%
  tidyr::pivot_wider(names_from = dir, values_from = n, values_fill = 0)
write.csv(n_deg, file.path(TAB_DIR, "06_n_DEGs_per_celltype.csv"), row.names = FALSE)

## Tile plot of top-20 genes (original "Top 20 DEGs Across 16 Clusters")
top20$gene_f <- factor(top20$gene, levels = rev(unique(top20$gene)))
p_tile <- ggplot(top20, aes(celltype, gene_f, fill = avg_log2FC)) +
  geom_tile(colour = "white") +
  scale_fill_gradient(low = "#FFF5EB", high = "#B30000") +
  labs(title = "Top 20 genes up in PDAC vs NOR, per cell type", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.y = element_text(size = 4), axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_tile, "06_top20_up_tile.png", width = 9, height = 16)

## Dot plots: top 10 (adj. p) genes per cell type, within that cell type
dir.create(file.path(FIG_DIR, "06_dotplots"), showWarnings = FALSE)
for (ct in names(deg_list)) {
  g <- deg_list[[ct]] %>% filter(avg_log2FC > 0) %>% arrange(p_val_adj) %>% head(10) %>% pull(gene)
  if (length(g) == 0) next
  sub <- subset(obj, celltype == ct)
  p <- DotPlot(sub, features = g, group.by = "condition") +
    scale_colour_gradientn(colours = c("blue", "green", "red")) +
    labs(title = paste("Top 10 genes up in PDAC:", ct)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(p, file.path("06_dotplots", paste0(gsub("[^A-Za-z0-9]+", "_", ct), ".png")),
            width = 8, height = 3.5)
}

## ComplexHeatmap of top-10 genes per cell type across all cell types
## (original used every cell; downsampled to 300 cells per type for rendering)
top10 <- unique(unlist(lapply(deg_list, function(d)
  head(d$gene[order(-d$avg_log2FC)][d$avg_log2FC[order(-d$avg_log2FC)] > 0], 10))))
Idents(obj) <- "celltype"
sub <- subset(obj, downsample = 300)
mat <- as.matrix(LayerData(sub, assay = "RNA", layer = "data")[top10, ])
mat <- t(scale(t(mat))); mat[is.na(mat)] <- 0
ann <- sub$celltype
cols <- setNames(scales::hue_pal()(length(levels(ann))), levels(ann))
png(file.path(FIG_DIR, "06_heatmap_top10_per_celltype.png"), width = 2400, height = 3200, res = 200)
draw(Heatmap(mat, name = "Scaled\nexpression", col = colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
             show_column_names = FALSE, cluster_columns = FALSE, column_split = ann,
             column_title_rot = 90, column_title_gp = gpar(fontsize = 8),
             row_names_gp = gpar(fontsize = 4),
             top_annotation = HeatmapAnnotation(celltype = ann, col = list(celltype = cols),
                                                show_legend = FALSE)))
dev.off()
log_msg("Done: cell-type DEGs")
