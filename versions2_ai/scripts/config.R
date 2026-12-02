## Shared configuration for the versions2_ai pipeline pipeline.
## Every numbered script sources this file first.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

## ---- Paths ---------------------------------------------------------------
## DATA_DIR must contain the Cell Ranger outputs laid out as in the original
## project (pdac_filtered/, adac_filtered/, pdac_raw/, adac_raw/).
DATA_DIR <- Sys.getenv(
  "PDAC_DATA_DIR",
  "data"
)
## Scripts are run from the versions2_ai/ folder (see run_all.sh).
ANALYSIS_DIR <- normalizePath(Sys.getenv("ANALYSIS_DIR", getwd()), mustWork = TRUE)
OBJ_DIR <- Sys.getenv("PDAC_OBJ_DIR", file.path(ANALYSIS_DIR, "objects"))  # large .rds (git-ignored)
RES_DIR <- Sys.getenv("PDAC_RES_DIR", file.path(ANALYSIS_DIR, "results"))
TAB_DIR <- file.path(RES_DIR, "tables")
FIG_DIR <- file.path(RES_DIR, "figures")
for (d in c(OBJ_DIR, TAB_DIR, FIG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## ---- Samples (GSE212966 / PRJNA878527) -----------------------------------
## Order and names follow Seuratv5_scrna-seq.Rmd. "NOR" = adjacent normal
## (stored in the original project as adac_*).
SAMPLES <- data.frame(
  sample = c(paste0("PDAC_", as.roman(1:10)), paste0("NOR_", as.roman(1:10))),
  srr = c("SRR21491966", "SRR21491967", "SRR21491972", "SRR21491975", "SRR21491979",
          "SRR21491982", "SRR21491983", "SRR21491984", "SRR21491986", "SRR21491987",
          "SRR21491988", "SRR21492001", "SRR21492003", "SRR21492004", "SRR21492005",
          "SRR21492006", "SRR21492007", "SRR21492008", "SRR21492014", "SRR21492015"),
  condition = rep(c("PDAC", "NOR"), each = 10),
  stringsAsFactors = FALSE
)
SAMPLES$sample <- as.character(SAMPLES$sample)
## development only: PDAC_TEST_SAMPLES="PDAC_I,NOR_I" runs on a subset
if (nzchar(Sys.getenv("PDAC_TEST_SAMPLES")))
  SAMPLES <- SAMPLES[SAMPLES$sample %in% strsplit(Sys.getenv("PDAC_TEST_SAMPLES"), ",")[[1]], ]
SAMPLES$filtered_dir <- file.path(
  DATA_DIR, ifelse(SAMPLES$condition == "PDAC", "pdac_filtered", "adac_filtered"),
  paste0(SAMPLES$srr, "_filtered_feature_bc_matrix"), "filtered_feature_bc_matrix")
SAMPLES$raw_dir <- file.path(
  DATA_DIR, ifelse(SAMPLES$condition == "PDAC", "pdac_raw", "adac_raw"),
  paste0(SAMPLES$srr, "_raw_feature_bc_matrix"))

## ---- Parameters (taken from the original scripts) ------------------------
SEED <- 42
PARAMS <- list(
  min_cells_create  = 3,      # CreateSeuratObject(min.cells = 3)
  min_features      = 200,    # CreateSeuratObject(min.features = 200)
  max_features      = 5000,   # subset(nFeature_RNA < 5000)
  max_counts        = 10000,  # subset(nCount_RNA < 10000)
  max_percent_mt    = 25,     # subset(percent.mt < 25)
  min_cells_gene    = 10,     # keep genes detected in >= 10 cells
  n_var_features    = 2000,
  n_pcs             = 50,
  dims              = 1:30,
  cluster_res       = 0.1
)

`%||%` <- function(a, b) if (is.null(a)) b else a

save_plot <- function(p, name, width = 8, height = 6, dpi = 200) {
  ggsave(file.path(FIG_DIR, name), plot = p, width = width, height = height,
         dpi = dpi, bg = "white", limitsize = FALSE)
}

log_msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)
