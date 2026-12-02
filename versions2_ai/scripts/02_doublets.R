## 02 - Doublet detection with scDblFinder (per sample)
## The original final object kept all 80,682 QC-passed cells (its cell-type
## table sums to exactly that), so doublets are FLAGGED here, not removed.
## Downstream steps can use the singlets only by filtering on scDblFinder.class.
source("scripts/config.R")
suppressPackageStartupMessages({
  library(scDblFinder)
  library(SingleCellExperiment)
  library(BiocParallel)
})

objs <- readRDS(file.path(OBJ_DIR, "01_qc_list.rds"))
rows <- list()

for (nm in names(objs)) {
  log_msg("scDblFinder: ", nm)
  obj <- objs[[nm]]
  sce <- SingleCellExperiment(assays = list(
    counts = LayerData(obj, assay = "RNA", layer = "counts")))
  set.seed(SEED)
  sce <- scDblFinder(sce, BPPARAM = SerialParam(RNGseed = SEED), verbose = FALSE)
  obj$scDblFinder.class <- as.character(sce$scDblFinder.class)
  obj$scDblFinder.score <- sce$scDblFinder.score
  n_dbl <- sum(obj$scDblFinder.class == "doublet")
  rows[[nm]] <- data.frame(sample = nm, cells = ncol(obj), doublets = n_dbl,
                           singlets = ncol(obj) - n_dbl,
                           doublet_rate_pct = round(100 * n_dbl / ncol(obj), 2))
  objs[[nm]] <- obj
}

dbl <- bind_rows(rows)
write.csv(dbl, file.path(TAB_DIR, "02_doublet_summary.csv"), row.names = FALSE)
print(dbl)
log_msg("Total doublets flagged: ", sum(dbl$doublets), " / ", sum(dbl$cells),
        "; singlets: ", sum(dbl$singlets))

saveRDS(objs, file.path(OBJ_DIR, "02_doublets_list.rds"))
log_msg("Done: objects/02_doublets_list.rds")
