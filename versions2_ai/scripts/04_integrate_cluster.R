## 04 - Integration across the 20 samples, dimensional reduction, clustering
## Parameters are the ones recorded in the @commands slot of the original
## integrated object (FindIntegrationAnchors on the SCT assays with
## normalization.method = "LogNormalize", reduction = "cca"; IntegrateData;
## FindVariableFeatures 2000; ScaleData; RunPCA 50; RunUMAP / FindNeighbors on
## PCs 1:30; FindClusters resolution 0.1). The display UMAP is then recomputed on
## PCs 1:10 with min.dist 0.1, as in seuratv3_scRNA-seq.Rmd.
source("scripts/config.R")
suppressPackageStartupMessages(library(patchwork))
options(future.globals.maxSize = 8 * 1024^3)
## identical results to stock IntegrateData, chunked over genes to fit in 12 GB
source("scripts/integrate_lowmem.R")

## Memory: integration only needs each sample's SCT `data` for the anchor
## features, so slim objects (SCT data, 2000 genes, metadata) go into anchoring.
## This gives the same anchors and integrated values as passing the full objects,
## and keeps IntegrateData within 12 GB. The RNA assay is re-attached afterwards.
## The anchor set is cached so a crash after anchoring does not repeat the ~2 h step.
anchor_rds <- file.path(OBJ_DIR, "04_anchors.rds")
if (file.exists(anchor_rds)) {
  log_msg("Loading cached anchors"); anchors <- readRDS(anchor_rds)
} else {
  objs <- lapply(setNames(SAMPLES$sample, SAMPLES$sample), function(nm)
    readRDS(file.path(OBJ_DIR, "03_per_sample", paste0(nm, ".rds"))))
  objs <- lapply(objs, function(o) { DefaultAssay(o) <- "SCT"; o })
  log_msg("SelectIntegrationFeatures")
  features <- SelectIntegrationFeatures(object.list = objs, nfeatures = PARAMS$n_var_features)
  objs <- lapply(objs, function(o) {
    a <- CreateAssayObject(data = GetAssayData(o, assay = "SCT", layer = "data")[features, ])
    CreateSeuratObject(a, assay = "SCT", meta.data = o@meta.data)
  })
  gc(verbose = FALSE)
  log_msg("FindIntegrationAnchors (CCA, 20 samples)")
  anchors <- FindIntegrationAnchors(object.list = objs, anchor.features = features,
                                    normalization.method = "LogNormalize", reduction = "cca",
                                    dims = 1:30, verbose = TRUE)
  rm(objs); gc(verbose = FALSE)
  saveRDS(anchors, anchor_rds)
}
log_msg("IntegrateData")
## IntegrateDataLean() = IntegrateData(anchors, normalization.method = "LogNormalize")
## with fewer in-memory copies (see scripts/integrate_lowmem.R; verified identical).
obj <- IntegrateDataLean(anchors, dims = 1:30, verbose = TRUE)
rm(anchors); gc(verbose = FALSE)

DefaultAssay(obj) <- "integrated"
obj <- FindVariableFeatures(obj, nfeatures = PARAMS$n_var_features)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, npcs = PARAMS$n_pcs, verbose = FALSE, seed.use = SEED)
save_plot(ElbowPlot(obj, ndims = PARAMS$n_pcs), "04_elbow.png", width = 7, height = 5)

obj <- RunUMAP(obj, reduction = "pca", dims = PARAMS$dims, reduction.name = "umap30",
               seed.use = SEED, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "pca", dims = PARAMS$dims, verbose = FALSE)
obj <- FindClusters(obj, resolution = PARAMS$cluster_res, random.seed = SEED, verbose = FALSE)
## display UMAP used for the original figures
obj <- RunUMAP(obj, dims = 1:10, min.dist = 0.1, n.neighbors = 30, reduction.name = "umap",
               seed.use = SEED, verbose = FALSE)

log_msg("Clusters at resolution ", PARAMS$cluster_res, ": ", nlevels(obj$seurat_clusters))
print(table(obj$seurat_clusters, obj$condition))
obj$condition <- factor(obj$condition, levels = c("NOR", "PDAC"))
obj$sample <- factor(obj$sample, levels = SAMPLES$sample)

p1 <- DimPlot(obj, reduction = "umap", label = TRUE, raster = TRUE) + ggtitle("Clusters (res 0.1)")
p2 <- DimPlot(obj, reduction = "umap", group.by = "condition", raster = TRUE,
              cols = c(NOR = "#4C9BE8", PDAC = "#E8704C"), shuffle = TRUE) + ggtitle("Condition")
save_plot(p1 + p2, "04_umap_clusters_condition.png", width = 15, height = 6.5)
save_plot(DimPlot(obj, reduction = "umap", split.by = "condition", label = TRUE, raster = TRUE),
          "04_umap_split_condition.png", width = 14, height = 6.5)
save_plot(DimPlot(obj, reduction = "umap", group.by = "sample", raster = TRUE, shuffle = TRUE),
          "04_umap_sample.png", width = 9, height = 7)
save_plot(DimPlot(obj, reduction = "umap30", label = TRUE, raster = TRUE) +
            ggtitle("UMAP on PCs 1:30 (clustering space)"), "04_umap_pcs1-30.png", width = 8, height = 6.5)
save_plot(FeaturePlot(obj, "scDblFinder.score", reduction = "umap", raster = TRUE),
          "04_umap_doublet_score.png", width = 7.5, height = 6.5)

## Re-attach the (SoupX-corrected) RNA counts and log-normalise them; marker and
## DE tests use this assay, as in the original (DefaultAssay "RNA" + JoinLayers).
obj[["integrated"]]$scale.data <- NULL
if ("SCT" %in% Assays(obj)) obj[["SCT"]] <- NULL
gc(verbose = FALSE)
log_msg("Re-attaching RNA assay")
rna <- lapply(SAMPLES$sample, function(nm) {
  o <- readRDS(file.path(OBJ_DIR, "03_per_sample", paste0(nm, ".rds")))
  CreateSeuratObject(LayerData(o, assay = "RNA", layer = "counts"))
})
rna <- merge(rna[[1]], rna[-1])
rna <- JoinLayers(rna)
obj[["RNA"]] <- CreateAssay5Object(counts = LayerData(rna, layer = "counts")[, colnames(obj)])
rm(rna); gc(verbose = FALSE)
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj, verbose = FALSE)

write.csv(as.data.frame.matrix(table(cluster = obj$seurat_clusters, obj$condition)),
          file.path(TAB_DIR, "04_cells_per_cluster_condition.csv"))
saveRDS(obj, file.path(OBJ_DIR, "04_integrated.rds"))
log_msg("Done: objects/04_integrated.rds")
