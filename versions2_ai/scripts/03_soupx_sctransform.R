## 03 - Ambient RNA correction (SoupX) and per-sample SCTransform
## SoupX follows the pp()/make_soup() functions of seuratv3_scRNA-seq.Rmd:
##   quick per-sample clustering (LogNormalize, 2000 vst genes, 50 PCs,
##   FindNeighbors dims 1:20, FindClusters res 0.5) -> SoupChannel(raw, filtered)
##   on shared genes -> autoEstCont -> adjustCounts(roundToInt = TRUE).
## Then SCTransform per sample (the integration in the original object was
## run on the per-sample SCT assays; see README "Provenance").
source("scripts/config.R")
suppressPackageStartupMessages(library(SoupX))

## Samples are processed one at a time and written to objects/03_per_sample/
## so memory stays low and an interrupted run resumes where it stopped.
PS_DIR <- file.path(OBJ_DIR, "03_per_sample"); dir.create(PS_DIR, showWarnings = FALSE)
objs <- readRDS(file.path(OBJ_DIR, "02_doublets_list.rds"))
rows <- list()

for (nm in names(objs)) {
  s <- SAMPLES[SAMPLES$sample == nm, ]
  out_rds <- file.path(PS_DIR, paste0(nm, ".rds")); out_csv <- sub("rds$", "csv", out_rds)
  if (file.exists(out_rds) && file.exists(out_csv)) {
    log_msg("SoupX: ", nm, " already done, skipping"); rows[[nm]] <- read.csv(out_csv); objs[[nm]] <- NULL; next
  }
  obj <- objs[[nm]]; objs[[nm]] <- NULL
  log_msg("SoupX: ", nm)

  ## soup groups (original pp())
  tmp <- NormalizeData(obj, verbose = FALSE)
  tmp <- FindVariableFeatures(tmp, nfeatures = 2000, selection.method = "vst", verbose = FALSE)
  tmp <- ScaleData(tmp, verbose = FALSE)
  tmp <- RunPCA(tmp, npcs = 50, verbose = FALSE, seed.use = SEED)
  tmp <- FindNeighbors(tmp, dims = 1:20, verbose = FALSE)
  tmp <- FindClusters(tmp, resolution = 0.5, verbose = FALSE, random.seed = SEED)
  soup_group <- setNames(as.character(tmp$seurat_clusters), colnames(tmp))
  rm(tmp)

  ## raw droplets; strip our "<sample>_" prefix to match Cell Ranger barcodes
  raw <- Read10X(data.dir = s$raw_dir)
  toc <- LayerData(obj, assay = "RNA", layer = "counts")
  colnames(toc) <- sub(paste0("^", nm, "_"), "", colnames(toc))
  names(soup_group) <- colnames(toc)
  common <- intersect(rownames(raw), rownames(toc))
  sc <- SoupChannel(raw[common, ], toc[common, ], calcSoupProfile = TRUE)
  sc <- setClusters(sc, soup_group)
  rho_status <- "autoEstCont"
  sc <- tryCatch(autoEstCont(sc, doPlot = FALSE, verbose = FALSE),
                 error = function(e) {
                   message("  autoEstCont failed (", conditionMessage(e), "); using rho = 0.05")
                   rho_status <<- "fallback_0.05"
                   setContaminationFraction(sc, 0.05)
                 })
  rho <- unique(sc$metaData$rho)[1]
  corrected <- adjustCounts(sc, roundToInt = TRUE, verbose = 0)
  colnames(corrected) <- paste0(nm, "_", colnames(corrected))
  rm(raw, sc)

  ## replace counts with SoupX-corrected counts (genes outside `common` dropped)
  meta <- obj@meta.data
  obj <- CreateSeuratObject(counts = corrected, project = s$condition, meta.data = meta)
  ## keep the QC-time library metrics; add post-SoupX metrics separately
  obj$nCount_RNA <- meta$nCount_RNA; obj$nFeature_RNA <- meta$nFeature_RNA
  obj$nCount_soupx <- Matrix::colSums(corrected)
  obj$soupx_rho <- rho

  rows[[nm]] <- data.frame(sample = nm, rho = round(rho, 4), rho_method = rho_status,
                           umi_before = sum(toc), umi_after = sum(corrected),
                           pct_umi_removed = round(100 * (1 - sum(corrected) / sum(toc)), 2))

  ## Normalisation: LogNormalize RNA (used for DE) + SCTransform (used for integration)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- SCTransform(obj, verbose = FALSE, seed.use = SEED)
  saveRDS(obj, out_rds); write.csv(rows[[nm]], out_csv, row.names = FALSE)
  rm(obj); gc(verbose = FALSE)
}
rm(objs)

soup <- bind_rows(rows)
write.csv(soup, file.path(TAB_DIR, "03_soupx_contamination.csv"), row.names = FALSE)
print(soup)
log_msg("Done: objects/03_per_sample/*.rds")
