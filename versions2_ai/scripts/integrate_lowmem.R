## Low-memory drop-in for Seurat's internal FindIntegrationMatrix /
## TransformDataMatrix (used by IntegrateData).
##
## Stock Seurat materialises a dense (n_anchors x n_features) "integration
## matrix". With all-pairwise CCA on 20 samples there are ~1.66 M anchor rows, so
## the last merge step needs > 12 GB and the process is OOM-killed.
## Each feature (column) is corrected independently:
##   integrated[, g] = expr2[, g] - t(W) %*% (expr2[a2, g] - expr1[a1, g])
## so computing it in feature chunks gives *identical* values with a small
## memory footprint. FindIntegrationMatrix now stores only the row names that
## FindWeights needs; TransformDataMatrix rebuilds each chunk on the fly.
local({
  ns <- asNamespace("Seurat")


  FindIntegrationMatrix_lowmem <- function(object, assay = NULL, integration.name = "integrated",
                                           features.integrate = NULL, verbose = TRUE) {
    neighbors <- GetIntegrationData(object, integration.name = integration.name, slot = "neighbors")
    anchors <- GetIntegrationData(object, integration.name = integration.name, slot = "anchors")
    if (verbose) message("Finding integration vectors (low-memory, chunked)")
    anchors2 <- neighbors$cells2[anchors[, "cell2"]]
    ## zero-column placeholder carrying the row names FindWeights() uses
    im <- matrix(numeric(0), nrow = length(anchors2), ncol = 0, dimnames = list(anchors2, NULL))
    SetIntegrationData(object, integration.name = integration.name,
                       slot = "integration.matrix", new.data = im)
  }

  TransformDataMatrix_lowmem <- function(object, assay = NULL, new.assay.name = "integrated",
                                         integration.name = "integrated", features.to.integrate = NULL,
                                         reduction = "cca", verbose = TRUE) {
    if (verbose) message("Integrating data (low-memory, chunked)")
    assay <- assay %||% DefaultAssay(object)
    if (inherits(object[[assay[1]]], "Assay5")) object <- JoinLayers(object)
    weights <- as.sparse(GetIntegrationData(object, integration.name = integration.name, slot = "weights"))
    neighbors <- GetIntegrationData(object, integration.name = integration.name, slot = "neighbors")
    anchors <- GetIntegrationData(object, integration.name = integration.name, slot = "anchors")
    nn.cells1 <- neighbors$cells1; nn.cells2 <- neighbors$cells2
    a1 <- nn.cells1[anchors[, "cell1"]]; a2 <- nn.cells2[anchors[, "cell2"]]
    dat <- GetAssayData(object, assay = assay, layer = "data")
    features.to.integrate <- features.to.integrate %||% rownames(dat)
    d1 <- t(dat[features.to.integrate, nn.cells1])
    d2 <- t(dat[features.to.integrate, nn.cells2])
    rm(dat)
    chunks <- split(seq_along(features.to.integrate),
                    ceiling(seq_along(features.to.integrate) / as.integer(Sys.getenv("INTEGRATE_CHUNK", "100"))))
    pieces <- lapply(chunks, function(j) {
      im <- as.matrix(d2[a2, j, drop = FALSE]) - as.matrix(d1[a1, j, drop = FALSE])
      out <- IntegrateDataC(integration_matrix = as.sparse(im), weights = weights,
                            expression_cells2 = as.sparse(d2[, j, drop = FALSE]))
      rm(im); gc(verbose = FALSE)
      out
    })
    integrated <- do.call(cbind, pieces); rm(pieces)
    dimnames(integrated) <- dimnames(d2)
    new.expression <- t(rbind(d1, integrated))
    new.expression <- new.expression[, colnames(object)]
    new.assay <- new(Class = "Assay", counts = new(Class = "dgCMatrix"), data = new.expression,
                     scale.data = matrix(), var.features = vector(),
                     meta.features = data.frame(row.names = rownames(new.expression)),
                     misc = NULL, key = Key(object = new.assay.name, quiet = TRUE))
    object[[new.assay.name]] <- new.assay
    object
  }

  environment(FindIntegrationMatrix_lowmem) <- ns
  environment(TransformDataMatrix_lowmem) <- ns
  assignInNamespace("FindIntegrationMatrix", FindIntegrationMatrix_lowmem, ns = "Seurat")
  assignInNamespace("TransformDataMatrix", TransformDataMatrix_lowmem, ns = "Seurat")
})

## FindWeights: identical weights, but the ScaleData/PCA used to compute them
## (a dense genes x cells matrix) is dropped from the object afterwards.
local({
  ns <- asNamespace("Seurat")
  if (!exists(".FindWeights_stock", envir = globalenv()))
    assign(".FindWeights_stock", get("FindWeights", envir = ns), envir = globalenv())
  FindWeights_lean <- function(object, ...) {
    object <- .FindWeights_stock(object, ...)
    for (a in Assays(object)) if (inherits(object[[a]], "Assay"))
      object[[a]]@scale.data <- matrix()
    for (r in Reductions(object)) object[[r]] <- NULL
    gc(verbose = FALSE)
    object
  }
  assignInNamespace("FindWeights", FindWeights_lean, ns = "Seurat")
})

## IntegrateDataLean(): same algorithm as Seurat::IntegrateData() ->
## PairwiseIntegrateReference() for the case used here (LogNormalize, every
## dataset a reference, default sample tree / k.weight / sd.weight, no
## weight.reduction), with fewer live copies of the data:
##  * no "unintegrated" merge of all objects (only cell order + metadata are kept)
##  * each merged node keeps only its integrated values, not the input assay too
##  * intermediates are freed before the next merge step.
## Returns a Seurat object with the "integrated" assay (data layer) and the
## per-cell metadata of the input objects.
IntegrateDataLean <- function(anchorset, new.assay.name = "integrated", dims = 1:30,
                              k.weight = 100, sd.weight = 1, eps = 0, verbose = TRUE) {
  ns <- asNamespace("Seurat")
  object.list <- slot(anchorset, "object.list")
  reference.objects <- slot(anchorset, "reference.objects")
  stopifnot(length(reference.objects) == length(object.list))
  features <- slot(anchorset, "anchor.features")
  features.to.integrate <- features
  anchors <- slot(anchorset, "anchors")
  offsets <- slot(anchorset, "offsets")
  objects.ncell <- sapply(object.list, ncol)
  similarity.matrix <- ns$CountAnchors(anchor.df = anchors, offsets = offsets, obj.lengths = objects.ncell)
  similarity.matrix <- similarity.matrix[reference.objects, reference.objects]
  sample.tree <- ns$BuildSampleTree(similarity.matrix = similarity.matrix)
  sample.tree <- ns$AdjustSampleTree(x = sample.tree, reference.objects = reference.objects)
  cellnames.list <- lapply(object.list, colnames)
  all.cells <- unlist(cellnames.list, use.names = FALSE)
  meta <- do.call(rbind, lapply(object.list, function(o) o@meta.data))
  rownames(meta) <- all.cells
  names(object.list) <- as.character(-(seq_along(object.list)))
  slot(anchorset, "object.list") <- list()          # the list now lives only here
  for (ii in seq_len(nrow(sample.tree))) {
    merge.pair <- as.character(sample.tree[ii, ])
    if (ncol(object.list[[merge.pair[2]]]) > ncol(object.list[[merge.pair[1]]])) {
      merge.pair <- rev(merge.pair); sample.tree[ii, ] <- as.numeric(merge.pair)
    }
    mk <- function(o) {   # == DietSeurat(...) + "ToIntegrate" assay in the original
      CreateSeuratObject(CreateAssayObject(
        data = GetAssayData(o, assay = DefaultAssay(o), layer = "data"), check.matrix = FALSE),
        assay = "ToIntegrate")
    }
    object.1 <- mk(object.list[[merge.pair[1]]])
    object.2 <- mk(object.list[[merge.pair[2]]])
    object.list[[merge.pair[[1]]]] <- NULL
    object.list[[merge.pair[[2]]]] <- NULL
    datasets <- ns$ParseMergePair(sample.tree, ii)
    if (verbose) message("Merging dataset ", paste(datasets$object2, collapse = " "),
                         " into ", paste(datasets$object1, collapse = " "))
    filtered.anchors <- anchors[anchors$dataset1 %in% datasets$object1 &
                                  anchors$dataset2 %in% datasets$object2, ]
    integrated.matrix <- ns$RunIntegration(
      filtered.anchors = filtered.anchors, normalization.method = "LogNormalize",
      reference = object.1, query = object.2, cellnames.list = cellnames.list,
      new.assay.name = new.assay.name, features.to.integrate = features.to.integrate,
      features = features, dims = dims, weight.reduction = NULL, k.weight = k.weight,
      sd.weight = sd.weight, eps = eps, verbose = verbose)
    rm(object.2, filtered.anchors); gc(verbose = FALSE)
    integrated.matrix <- cbind(integrated.matrix,
                               GetAssayData(object.1, layer = "data")[features.to.integrate, ])
    rm(object.1); gc(verbose = FALSE)
    node <- CreateSeuratObject(CreateAssayObject(data = integrated.matrix, check.matrix = FALSE),
                               assay = new.assay.name)
    rm(integrated.matrix)
    object.list[[as.character(ii)]] <- node
    rm(node); gc(verbose = FALSE)
  }
  integrated.data <- GetAssayData(object.list[[as.character(ii)]], assay = new.assay.name,
                                  layer = "data")[, all.cells]
  rm(object.list); gc(verbose = FALSE)
  out <- CreateSeuratObject(CreateAssayObject(data = integrated.data, check.matrix = FALSE),
                            assay = new.assay.name, meta.data = meta)
  VariableFeatures(out) <- features
  out <- SetIntegrationData(out, integration.name = "Integration", slot = "sample.tree",
                            new.data = sample.tree)
  out[["FindIntegrationAnchors"]] <- slot(anchorset, "command")
  out
}
