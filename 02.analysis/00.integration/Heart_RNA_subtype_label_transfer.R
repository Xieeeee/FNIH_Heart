#!/usr/bin/env Rscript
# =============================================================================
# Heart_RNA_subtype_label_transfer.R
# =============================================================================
#
# README
# ------
#
# Purpose
#   This script makes the subtype prediction files that
#   00.Heart_RNA_integration.ipynb reads in the section
#   "Label transfer (cell subtypes)":
#     integration/subcluster/integrated/
#       {CAREHF,DPT}_<celltype>_int_from_cca_harmony_int_from_cca_subtype.predict.k5.xls
#   It joins the separate scripts that we ran for each major cell type.
#
# Method (as in the Methods of the paper)
#   Major cell types are first transferred in 00.Heart_RNA_integration.ipynb
#   (section "Label transfer (major cell types)"): weighted vote of the 25
#   nearest FNIH Multiome neighbours in the CCA-integrated PCA space.
#   For subtypes, this script applies the same procedure inside each major
#   cell type, with the 5 nearest reference neighbours:
#     Step 1  split      Split the three datasets by major cell type.
#     Step 2  integrate  For each major type: SCTransform each dataset, then
#                        Seurat CCA integration (3000 genes, CCA dims 1:50,
#                        30 PCs).
#     Step 3  harmony    Harmony on the 30 integrated PCs. Batch variables:
#                        sequencing library ("BATCH") and sex ("Gender").
#     Step 4  predict    For each query cell, find the 5 nearest FNIH
#                        Multiome cells in Harmony space (RANN::nn2). Convert
#                        the distances to weights (NDnorm, rows sum to 1) and
#                        sum the weights per reference subtype. The top
#                        subtype is "predict.label"; its summed weight (0 to 1)
#                        is "predict.score".
#     Step 5  collect    Combine all predictions in one table.
#
#
# Inputs
#   --fnih     Seurat object (.qs or .rds), FNIH Multiome RNA, raw counts.
#              Metadata must have "cell.sub_types" (reference subtype labels),
#              "BATCH" and "Gender".
#   --carehf   Same, CARE-HF Multiome RNA ("BATCH" and "Gender" required).
#   --dpt      Same, Droplet Paired-Tag RNA ("BATCH" and "Gender" required).
#   --major    Major cell type for every cell: either the integrated object
#              saved by 00.Heart_RNA_integration.ipynb
#              (CAREHF_Multiome_DPT_RNA_int.obj.qs) or a table (.tsv/.csv)
#              with row names = cell IDs. Both need columns "orig.ident"
#              (MULTIOME, CAREHF or DPT) and "nn2.celltype".
#   Cell names must be the same in all inputs.
#
# Outputs (under --outdir, default integration/subcluster)
#   fnih_multiome/<celltype>.qs, carehf_multiome/<celltype>.qs,
#   fnih_dpt/<celltype>.qs                                       step 1
#   integrated/<celltype>.int.qs, integrated/<celltype>.anchors.qs  step 2
#   integrated/<celltype>_int_from_cca.int.qs                    step 3
#   integrated/{CAREHF,DPT}_<prefix>_subtype.predict.k5.xls      step 4
#     <prefix> = <celltype>_int_from_cca_harmony_int_from_cca
#     columns: predict.label ("label_<subtype>"), predict.score
#   integrated/subtype_predictions_all.tsv                       step 5
#
# Usage
#   S=Heart_RNA_subtype_label_transfer.R
#   A="--fnih=fnih.qs --carehf=carehf.qs --dpt=dpt.qs --major=CAREHF_Multiome_DPT_RNA_int.obj.qs"
#   Rscript $S --step=split $A
#   for ct in Adipocyte aCM Endocardial Endothelial Epicardial Fibroblast \
#             Lymphoid Myeloid Neuronal Pericyte SM vCM; do
#     Rscript $S --step=integrate --celltype=$ct
#     Rscript $S --step=harmony   --celltype=$ct
#     Rscript $S --step=predict   --celltype=$ct
#   done
#   Rscript $S --step=collect
#   Options: --outdir=<dir> (default integration/subcluster), --k=5,
#            --threads=8.
#
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(Seurat)
  library(harmony)
  library(RANN)
})
options(future.globals.maxSize = 180000 * 1024^2)

# -----------------------------------------------------------------------------
# Options
# -----------------------------------------------------------------------------
parse_args <- function(x) {
  out <- list()
  for (a in x) {
    a <- sub("^--", "", a)
    if (grepl("=", a)) out[[sub("=.*", "", a)]] <- sub("^[^=]*=", "", a) else out[[a]] <- TRUE
  }
  out
}

opt <- list(step = NULL, celltype = NULL, fnih = NULL, carehf = NULL, dpt = NULL,
            major = NULL, outdir = "integration/subcluster", k = 5, threads = 8)
opt <- modifyList(opt, parse_args(commandArgs(trailingOnly = TRUE)))
opt$k <- as.integer(opt$k)
opt$threads <- as.integer(opt$threads)

DATASET_DIRS <- c(MULTIOME = "fnih_multiome", CAREHF = "carehf_multiome", DPT = "fnih_dpt")

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
read_obj <- function(path) {
  if (grepl("\\.qs$", path, ignore.case = TRUE)) return(qs::qread(path, nthreads = opt$threads))
  if (grepl("\\.rds$", path, ignore.case = TRUE)) return(readRDS(path))
  stop("File must end with .qs or .rds: ", path)
}

save_obj <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  qs::qsave(x, path, preset = "balanced", nthreads = opt$threads)
}

out_path <- function(...) file.path(opt$outdir, ...)

read_major <- function(path) {
  if (grepl("\\.(qs|rds)$", path, ignore.case = TRUE)) {
    m <- read_obj(path)@meta.data
  } else {
    sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"
    m <- read.table(path, header = TRUE, row.names = 1, sep = sep, check.names = FALSE)
  }
  miss <- setdiff(c("orig.ident", "nn2.celltype"), colnames(m))
  if (length(miss) > 0) stop("--major lacks columns: ", paste(miss, collapse = ", "))
  m
}

# Convert neighbour distances (rows = query cells, columns = neighbours 1..k,
# sorted by distance) to weights that sum to 1 in each row. Distances are
# scaled by the k-th neighbour distance.
NDnorm <- function(D) {
  cellfilter <- (D[, ncol(D)] == 0)
  D <- 1 - (D / D[, ncol(D)])
  D[cellfilter, ] <- 1
  sd <- 1
  D <- 1 - exp(-D * (sd^2) / 4)
  D <- D / (rowSums(D) + 1e-6)
  D
}

# -----------------------------------------------------------------------------
# Step 1: split the three datasets by major cell type
# -----------------------------------------------------------------------------
step_split <- function() {
  nmeta <- read_major(opt$major)
  srcs <- c(MULTIOME = opt$fnih, CAREHF = opt$carehf, DPT = opt$dpt)
  for (ds in names(srcs)) {
    if (is.null(srcs[[ds]])) stop("Give the RNA object for ", ds)
    x <- read_obj(srcs[[ds]])
    if (inherits(x[["RNA"]], "Assay5")) x[["RNA"]] <- JoinLayers(x[["RNA"]])
    x <- CreateSeuratObject(GetAssayData(x, assay = "RNA", layer = "counts"), meta.data = x@meta.data)
    for (ct in unique(na.omit(nmeta$nn2.celltype))) {
      cells <- intersect(rownames(nmeta)[nmeta$orig.ident == ds & nmeta$nn2.celltype %in% ct],
                         colnames(x))
      save_obj(subset(x, cells = cells), out_path(DATASET_DIRS[[ds]], paste0(ct, ".qs")))
    }
  }
}

# -----------------------------------------------------------------------------
# Step 2: SCTransform + CCA integration for one major cell type
# -----------------------------------------------------------------------------
step_integrate <- function(ct) {
  ref  <- read_obj(out_path(DATASET_DIRS[["MULTIOME"]], paste0(ct, ".qs")))
  ref2 <- read_obj(out_path(DATASET_DIRS[["CAREHF"]], paste0(ct, ".qs")))
  mmg  <- read_obj(out_path(DATASET_DIRS[["DPT"]], paste0(ct, ".qs")))
  obj_list <- list(ref2, ref, mmg)

  obj_list <- lapply(obj_list, FUN = SCTransform)
  nfeature <- SelectIntegrationFeatures(obj_list, nfeatures = 3000)
  obj_list <- PrepSCTIntegration(obj_list, anchor.features = nfeature)
  obj.anchors <- FindIntegrationAnchors(obj_list, normalization.method = "SCT",
                                        anchor.features = nfeature,
                                        dims = 1:50, reduction = "cca")
  save_obj(obj.anchors, out_path("integrated", paste0(ct, ".anchors.qs")))

  obj <- IntegrateData(anchorset = obj.anchors, normalization.method = "SCT")
  rm(obj.anchors, obj_list); gc()
  DefaultAssay(obj) <- "integrated"
  obj <- RunPCA(obj, npcs = 30, verbose = FALSE)
  obj <- RunUMAP(obj, reduction = "pca", dims = 1:30, verbose = FALSE)
  obj <- FindNeighbors(obj, reduction = "pca", dims = 1:30)
  obj <- FindClusters(obj, algorithm = 4, method = "igraph", resolution = 1, verbose = FALSE)

  obj@meta.data[colnames(ref2), "orig.ident"] <- "CAREHF"
  obj@meta.data[colnames(mmg), "orig.ident"] <- "DPT"
  obj@meta.data[colnames(ref), "orig.ident"] <- "MULTIOME"
  save_obj(obj, out_path("integrated", paste0(ct, ".int.qs")))
}

# -----------------------------------------------------------------------------
# Step 3: Harmony on the integrated PCs (batch = library + sex)
# -----------------------------------------------------------------------------
step_harmony <- function(ct) {
  obj <- read_obj(out_path("integrated", paste0(ct, ".int.qs")))
  miss <- setdiff(c("BATCH", "Gender"), colnames(obj@meta.data))
  if (length(miss) > 0) stop("Object lacks metadata: ", paste(miss, collapse = ", "))
  obj <- RunHarmony(obj, group.by.vars = c("BATCH", "Gender"), reduction.use = "pca")
  obj <- RunUMAP(obj, dims = 1:30, reduction = "harmony",
                 return.model = TRUE, seed.use = 921, metric = "cosine",
                 n.neighbors = 15, min.dist = 0.1, n.components = 2L, umap.method = "uwot",
                 uwot.sgd = TRUE, verbose = FALSE, reduction.name = "haumap")
  save_obj(obj, out_path("integrated", paste0(ct, "_int_from_cca.int.qs")))
}

# -----------------------------------------------------------------------------
# Step 4: weighted kNN (k = 5) subtype prediction
# -----------------------------------------------------------------------------
step_predict <- function(ct) {
  obj <- read_obj(out_path("integrated", paste0(ct, "_int_from_cca.int.qs")))
  prefix <- paste0(ct, "_int_from_cca_harmony_int_from_cca")
  emb <- Embeddings(obj, "harmony")
  rcell <- colnames(obj)[obj$orig.ident == "MULTIOME"]

  # One-hot matrix of reference subtypes; columns "label_<subtype>".
  lab <- factor(obj@meta.data[rcell, "cell.sub_types"])
  labelref <- diag(nlevels(lab))[as.integer(lab), , drop = FALSE]
  colnames(labelref) <- paste0("label_", levels(lab))

  knn <- list()
  for (ds in c("CAREHF", "DPT")) {
    qcell <- colnames(obj)[obj$orig.ident == ds]
    message("Predict ", ds, " ", ct, ": ", length(qcell), " query cells, k = ", opt$k)
    nn <- nn2(data = emb[rcell, , drop = FALSE], query = emb[qcell, , drop = FALSE],
              k = opt$k, searchtype = "standard")
    W <- NDnorm(nn$nn.dists)
    knn[[ds]] <- list(idx = nn$nn.idx, dist = nn$nn.dists, weight = W)

    # Sum the neighbour weights per subtype.
    score <- Reduce(`+`, lapply(seq_len(opt$k), function(j) W[, j] * labelref[nn$nn.idx[, j], , drop = FALSE]))
    pred <- data.frame(predict.label = colnames(score)[apply(score, 1, which.max)],
                       predict.score = apply(score, 1, max),
                       row.names = qcell)
    write.table(pred, out_path("integrated", paste0(ds, "_", prefix, "_subtype.predict.k", opt$k, ".xls")),
                sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE)
  }
  saveRDS(knn, out_path("integrated", paste0("CAREHF_Multiome_DPT_RNA_int.", prefix, ".RANN.toFNIH.rds")))
}

# -----------------------------------------------------------------------------
# Step 5: combine all predictions
# -----------------------------------------------------------------------------
step_collect <- function() {
  pat <- paste0("_int_from_cca_harmony_int_from_cca_subtype\\.predict\\.k", opt$k, "\\.xls$")
  fl <- list.files(out_path("integrated"), pattern = pat)
  pred <- do.call(rbind, lapply(fl, function(f) {
    read.table(out_path("integrated", f), header = TRUE) %>%
      mutate(cell = rownames(.),
             dataset = sub("^([^_]+)_.*", "\\1", f),
             celltype = sub("^([^_]+)_([^_]+)_.*", "\\2", f))
  }))
  pred$predict.label <- sub("^label_", "", pred$predict.label)
  pred <- pred[, c("cell", "dataset", "celltype", "predict.label", "predict.score")]
  write.table(pred, out_path("integrated", "subtype_predictions_all.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  message(sprintf("%d query cells; %.1f%% have predict.score >= 0.8",
                  nrow(pred), 100 * mean(pred$predict.score >= 0.8)))
}

# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
if (sys.nframe() == 0) {
  if (is.null(opt$step)) stop("Give --step (split, integrate, harmony, predict, collect)")
  if (opt$step %in% c("integrate", "harmony", "predict") && is.null(opt$celltype)) {
    stop("Give --celltype for step ", opt$step)
  }
  switch(opt$step,
         split     = step_split(),
         integrate = step_integrate(opt$celltype),
         harmony   = step_harmony(opt$celltype),
         predict   = step_predict(opt$celltype),
         collect   = step_collect(),
         stop("Unknown step: ", opt$step))
}
