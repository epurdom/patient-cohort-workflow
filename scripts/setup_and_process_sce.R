h5ad_fp <- file.path(raw_data_dir, "raw.h5ad")

## 1) Load as SCE (lazy/HDF5) and import AnnData .raw
begtime <- proc.time()
sce_object <- zellkonverter::readH5AD(h5ad_fp, use_hdf5 = TRUE, raw = TRUE)
recordTime(proc.time() - begtime, "Load raw h5ad")
stopifnot("raw" %in% altExpNames(sce_object))
raw_alt <- altExp(sce_object, "raw")

# In AnnData .raw the matrix is usually named "X"
raw_assay <- if ("counts" %in% assayNames(raw_alt)) "counts" else "X"

# Optional: align gene names
if (is.null(rownames(raw_alt)) && !is.null(rownames(sce_object))) {
  rownames(raw_alt) <- rownames(sce_object)
}

# Assign RAW COUNTS into main assays by position (dims match; cols match)
assay(sce_object, "counts", withDimnames = FALSE) <- assay(raw_alt, raw_assay)

## 3) Gentle detection filter on RAW COUNTS (expressed in >= 10 cells)
begtime <- proc.time()
keep <- Matrix::rowSums(counts(sce_object) > 0) >= 10
sce_object  <- sce_object[keep, , drop = FALSE]
recordTime(proc.time() - begtime, "Raw-count gene filtering")
message("After raw-count filter: ", paste(dim(sce_object), collapse = " x "))

## 4) Fast normalization from raw counts (scrapper) and set logcounts
begtime <- proc.time()
mat  <- counts(sce_object)  # sparse OK
sf   <- scrapper::centerSizeFactors(Matrix::colSums(mat))
lmat <- scrapper::normalizeCounts(mat, size.factors = pmax(0.001, sf))
assay(sce_object, "logcounts", withDimnames = FALSE) <- log1p(lmat)
recordTime(proc.time() - begtime, "Normalization and logcounts")
message("scrapper normalization done; logcounts set via log1p(normalized).")

## 5) HVG via scrapper variances (no scran::modelGeneVar)
begtime <- proc.time()
blk <- NULL
if ("Patient" %in% colnames(colData(sce_object))) blk <- colData(sce_object)$Patient
vg    <- scrapper::modelGeneVariances(lmat, block = blk)
stats <- vg$statistics
if (is.null(rownames(stats))) rownames(stats) <- rownames(sce_object)

# Rank by residuals (bio-like signal); top 2000 (or fewer if <2000 genes)
n_top <- min(2000, nrow(stats))
ord   <- order(stats[, "residuals"], decreasing = TRUE, na.last = NA)
selected_genes <- rownames(stats)[head(ord, n_top)]

## Save HVG list for future reuse TODO: we can remove
hvg_fp <- getOutputResultPath("hvg_scrapper_residuals_top2000_new.rds")
saveRDS(selected_genes, hvg_fp)
recordTime(proc.time() - begtime, "HVG modeling and selection")
message("Saved HVG list to: ", hvg_fp)

## 6) PCA on HVGs (Pulling subset into RAM first to eliminate HDF5 disk bottlenecks)
begtime <- proc.time()

# 1. Extract the logcounts matrix for JUST your 2,000 genes
hvg_matrix <- assay(sce_object, "logcounts")[selected_genes, ]

# 2. Force it out of HDF5/DelayedArray and into a real RAM-based sparse matrix
hvg_matrix <- as(hvg_matrix, "dgCMatrix")

# 3. Compute PCA on the in-memory HVG matrix and attach it to the SCE
set.seed(1)
reducedDim(sce_object, "PCA") <- scater::calculatePCA(
  hvg_matrix,
  ncomponents = 20,
  BSPARAM     = BiocSingular::IrlbaParam()
)

recordTime(proc.time() - begtime, "PCA on HVGs")
message("PCA Done")



## 7) UMAP
begtime <- proc.time()
set.seed(1)
sce_object <- scater::runUMAP(sce_object, dimred = "PCA", n_dimred = 10)
recordTime(proc.time() - begtime, "UMAP on PCA")
message("UMAP Done")

## 8) Clustering (graph-based on PCA; Louvain by default)
begtime <- proc.time()
set.seed(1)
cl <- scran::clusterCells(
  sce_object,
  use.dimred = "PCA",
  BLUSPARAM  = bluster::NNGraphParam(
    k = 15,
    type = "jaccard",
    cluster.fun = "louvain",
    BNPARAM = BiocNeighbors::AnnoyParam()
  )
)
colLabels(sce_object) <- factor(cl)
recordTime(proc.time() - begtime, "Initial clustering on PCA")

# 9) Preprocess metadata 
# # Clean disease_state
metadata_object <- as.data.frame(colData(sce_object))
ds <- as.character(metadata_object[["disease_state"]])
ds[is.na(ds) | ds %in% c("na", "NA", "", "Na")] <- "normal"
ds <- tolower(ds)
metadata_object[["disease_state"]] <- factor(ds)

metadata_object$total_counts <- colSums(counts(sce_object))
metadata_object$num_genes <- colSums(counts(sce_object) > 0)
metadata_object$prop_zeros <- colMeans(counts(sce_object) == 0)

metadata_object$final_sample <- factor(interaction(metadata_object$sample_uuid,metadata_object$Processing_Cohort))

colData(sce_object) <- DataFrame(metadata_object)
## Save HVG/dimred object (keeps all assays, no gene rows dropped)
# hvg_dir <- file.path(results_dir, "sce_qc_h5se")
# HDF5Array::saveHDF5SummarizedExperiment(
#   sce,
#   dir      = hvg_dir,
#   replace  = TRUE,
#   verbose  = TRUE
# )

message("=== Pipeline finished successfully (raw→scrapper norm→HVG→PCA→UMAP) ===")
