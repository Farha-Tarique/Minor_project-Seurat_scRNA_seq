## 01 - Load Cell Ranger matrices, create Seurat objects, cell- and gene-level QC
## Mirrors the "CREATE SEURAT OBJECT" and "QUALITY CONTROL" chunks of
## Seuratv5_scrna-seq.Rmd / seuratv3_scRNA-seq.Rmd, written as one loop.
source("scripts/config.R")
suppressPackageStartupMessages(library(patchwork))

qc_rows <- list()
qc_meta <- list()
objs <- list()

for (i in seq_len(nrow(SAMPLES))) {
  s <- SAMPLES[i, ]
  log_msg("Reading ", s$sample, " (", s$srr, ")")
  counts <- Read10X(data.dir = s$filtered_dir)
  n_barcodes <- ncol(counts)

  obj <- CreateSeuratObject(counts = counts, project = s$condition,
                            min.cells = PARAMS$min_cells_create,
                            min.features = PARAMS$min_features)
  obj <- RenameCells(obj, add.cell.id = s$sample)
  obj$sample <- s$sample
  obj$srr <- s$srr
  obj$condition <- s$condition
  obj <- PercentageFeatureSet(obj, pattern = "^MT-", col.name = "percent.mt")

  cells_before <- ncol(obj); genes_before <- nrow(obj)
  md <- obj@meta.data[, c("sample", "condition", "nCount_RNA", "nFeature_RNA", "percent.mt")]
  md$pass_qc <- with(md, nFeature_RNA < PARAMS$max_features &
                         nCount_RNA < PARAMS$max_counts &
                         percent.mt < PARAMS$max_percent_mt)
  qc_meta[[s$sample]] <- md

  ## Cell filter (identical thresholds to the original)
  obj <- subset(obj, subset = nFeature_RNA < PARAMS$max_features &
                              nCount_RNA < PARAMS$max_counts &
                              percent.mt < PARAMS$max_percent_mt)
  ## Gene filter: genes detected in >= 10 of the retained cells
  cnt <- LayerData(obj, assay = "RNA", layer = "counts")
  keep_genes <- rownames(cnt)[Matrix::rowSums(cnt > 0) >= PARAMS$min_cells_gene]
  obj <- subset(obj, features = keep_genes)

  qc_rows[[s$sample]] <- data.frame(
    sample = s$sample, srr = s$srr, condition = s$condition,
    barcodes_cellranger = n_barcodes,
    cells_before_qc = cells_before, cells_after_qc = ncol(obj),
    genes_before_qc = genes_before, genes_after_qc = nrow(obj),
    median_nCount = median(obj$nCount_RNA), median_nFeature = median(obj$nFeature_RNA),
    median_percent_mt = round(median(obj$percent.mt), 2)
  )
  objs[[s$sample]] <- obj
}

qc_tab <- bind_rows(qc_rows)
write.csv(qc_tab, file.path(TAB_DIR, "01_qc_summary.csv"), row.names = FALSE)
print(qc_tab)
log_msg("Total cells after QC: ", sum(qc_tab$cells_after_qc),
        " (PDAC ", sum(qc_tab$cells_after_qc[qc_tab$condition == "PDAC"]),
        ", NOR ", sum(qc_tab$cells_after_qc[qc_tab$condition == "NOR"]), ")")

## QC figures: one panel per metric, all samples, before vs after filtering
md_all <- bind_rows(qc_meta)
md_all$sample <- factor(md_all$sample, levels = SAMPLES$sample)
long <- tidyr::pivot_longer(md_all, c(nFeature_RNA, nCount_RNA, percent.mt),
                            names_to = "metric", values_to = "value")
thr <- data.frame(metric = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                  value = c(PARAMS$max_features, PARAMS$max_counts, PARAMS$max_percent_mt))
p_before <- ggplot(long, aes(sample, value, fill = condition)) +
  geom_violin(scale = "width", linewidth = 0.2) +
  geom_hline(data = thr, aes(yintercept = value), linetype = 2, colour = "grey30") +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(NOR = "#4C9BE8", PDAC = "#E8704C")) +
  labs(title = "QC metrics before filtering (dashed line = threshold)", x = NULL, y = NULL) +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_before, "01_qc_violin_before.png", width = 12, height = 9)

p_after <- ggplot(subset(long, pass_qc), aes(sample, value, fill = condition)) +
  geom_violin(scale = "width", linewidth = 0.2) +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(NOR = "#4C9BE8", PDAC = "#E8704C")) +
  labs(title = "QC metrics after filtering", x = NULL, y = NULL) +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_after, "01_qc_violin_after.png", width = 12, height = 9)

p_scatter <- ggplot(md_all, aes(nCount_RNA, nFeature_RNA, colour = pass_qc)) +
  geom_point(size = 0.15, alpha = 0.4) +
  facet_wrap(~sample, ncol = 5) +
  scale_colour_manual(values = c(`TRUE` = "grey20", `FALSE` = "red")) +
  labs(title = "nCount vs nFeature per sample (red = removed by QC)") +
  theme_bw(base_size = 9)
save_plot(p_scatter, "01_qc_scatter.png", width = 14, height = 10)

saveRDS(objs, file.path(OBJ_DIR, "01_qc_list.rds"))
log_msg("Done: objects/01_qc_list.rds")
