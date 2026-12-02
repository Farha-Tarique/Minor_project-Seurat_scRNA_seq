## 07 - Global PDAC vs NOR differential expression + GO / KEGG enrichment
## Mirrors the last part of seuratv3_scRNA-seq.Rmd:
##   FindMarkers(ident.1 = "PDAC", ident.2 = "NOR") on the RNA assay,
##   volcano plot, key genes (padj < 0.05 & |log2FC| > 1),
##   top 80 genes with padj < 0.01 -> enrichGO (BP) + enrichKEGG.
source("scripts/config.R")
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggrepel)
})

obj <- readRDS(file.path(OBJ_DIR, "05_annotated.rds"))
DefaultAssay(obj) <- "RNA"
Idents(obj) <- "condition"

log_msg("FindMarkers PDAC vs NOR (all cells)")
markers <- FindMarkers(obj, ident.1 = "PDAC", ident.2 = "NOR",
                       min.pct = 0.25, logfc.threshold = 0.25)
markers$gene <- rownames(markers)
markers$direction <- ifelse(markers$avg_log2FC > 0, "up_in_PDAC", "down_in_PDAC")
write.csv(markers, file.path(TAB_DIR, "07_DEG_PDAC_vs_NOR_all_cells.csv"), row.names = FALSE)

key <- subset(markers, p_val_adj < 0.05 & abs(avg_log2FC) > 1)
write.csv(key, file.path(TAB_DIR, "07_key_DEGs_padj0.05_log2FC1.csv"), row.names = FALSE)
log_msg("DEGs: ", nrow(markers), "; key genes (|log2FC|>1, padj<0.05): ", nrow(key),
        " (", sum(key$avg_log2FC > 0), " up / ", sum(key$avg_log2FC < 0), " down in PDAC)")

## Volcano (the original plotted NOR vs PDAC; here sign is PDAC relative to NOR)
markers$neglog10p <- -log10(pmax(markers$p_val_adj, 1e-300))
markers$class <- with(markers, ifelse(p_val_adj < 0.05 & avg_log2FC > 1, "Up in PDAC",
                               ifelse(p_val_adj < 0.05 & avg_log2FC < -1, "Down in PDAC", "n.s.")))
lab <- markers %>% filter(class != "n.s.") %>% group_by(class) %>%
  slice_max(abs(avg_log2FC) * neglog10p, n = 15)
p_vol <- ggplot(markers, aes(avg_log2FC, neglog10p, colour = class)) +
  geom_point(size = 0.8, alpha = 0.6) +
  geom_text_repel(data = lab, aes(label = gene), size = 3, max.overlaps = 50, show.legend = FALSE) +
  scale_colour_manual(values = c(`Up in PDAC` = "#C0392B", `Down in PDAC` = "#2E86C1", n.s. = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = 2, colour = "grey50") +
  labs(title = "PDAC vs NOR, all cells", x = "avg log2FC (PDAC / NOR)",
       y = "-log10 adjusted p", colour = NULL) +
  theme_bw(base_size = 12)
save_plot(p_vol, "07_volcano_PDAC_vs_NOR.png", width = 9, height = 7)

## Heatmap of top 50 DEGs (by adjusted p), as in the original
top50 <- markers %>% arrange(p_val_adj, desc(abs(avg_log2FC))) %>% head(50)
sub <- subset(obj, downsample = 1500)          # per-condition downsample for plotting
sub <- ScaleData(sub, features = top50$gene, verbose = FALSE)
p_hm <- DoHeatmap(sub, features = top50$gene, group.by = "condition", size = 4) +
  ggtitle("Top 50 DEGs (adjusted p): PDAC vs NOR")
save_plot(p_hm, "07_heatmap_top50_DEGs.png", width = 9, height = 10)

## ---- Enrichment: top 80 genes with padj < 0.01 (original selection) -------
top80 <- markers %>% filter(p_val_adj < 0.01) %>% arrange(p_val_adj) %>% head(80)
write.csv(top80, file.path(TAB_DIR, "07_top80_DEGs_for_enrichment.csv"), row.names = FALSE)
ids <- bitr(top80$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

ego <- enrichGO(gene = ids$ENTREZID, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
write.csv(as.data.frame(ego), file.path(TAB_DIR, "07_GO_BP_top80.csv"), row.names = FALSE)

ekegg <- tryCatch(
  enrichKEGG(gene = ids$ENTREZID, organism = "hsa", pvalueCutoff = 0.05),
  error = function(e) { message("KEGG failed: ", conditionMessage(e)); NULL })
if (!is.null(ekegg)) {
  ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.csv(as.data.frame(ekegg), file.path(TAB_DIR, "07_KEGG_top80.csv"), row.names = FALSE)
}

if (nrow(as.data.frame(ego)) > 0)
  save_plot(dotplot(ego, showCategory = 15) + ggtitle("GO BP: top 80 PDAC vs NOR DEGs"),
            "07_GO_BP_dotplot.png", width = 9, height = 8)
if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0)
  save_plot(dotplot(ekegg, showCategory = 15) + ggtitle("KEGG: top 80 PDAC vs NOR DEGs"),
            "07_KEGG_dotplot.png", width = 9, height = 8)

## ---- Enrichment split by direction (key genes), an addition ---------------
## The original enriched one mixed list; up- and down-regulated genes are
## also tested separately here so pathway direction can be read off.
for (dirn in c("up", "down")) {
  g <- if (dirn == "up") key$gene[key$avg_log2FC > 0] else key$gene[key$avg_log2FC < 0]
  if (length(g) < 5) next
  e <- bitr(g, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  go <- enrichGO(e$ENTREZID, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                 pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(go), file.path(TAB_DIR, paste0("07_GO_BP_key_", dirn, "_in_PDAC.csv")),
            row.names = FALSE)
  kg <- tryCatch(enrichKEGG(e$ENTREZID, organism = "hsa", pvalueCutoff = 0.05),
                 error = function(err) NULL)
  if (!is.null(kg)) {
    kg <- setReadable(kg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    write.csv(as.data.frame(kg), file.path(TAB_DIR, paste0("07_KEGG_key_", dirn, "_in_PDAC.csv")),
              row.names = FALSE)
  }
}
log_msg("Done: global DEG + enrichment")
