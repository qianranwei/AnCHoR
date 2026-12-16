# Run from the project root. With no slice IDs, process every DLPFC slice.
# Rscript results/spatial_compare/BayesSpace/BayesSpace_analyze.R 151507
# Optional environment variables: DLPFC_DATA_DIR, BAYESSPACE_OUTPUT_DIR,
# BAYESSPACE_NREP (default 10000), BAYESSPACE_BURN_IN (default 1000).
# Rerunning replaces the selected slices' metadata.tsv and the run-level summaries.

run_bayesspace <- function(
  datadir = Sys.getenv("DLPFC_DATA_DIR", "E:/Data/stRNA/DLPFC"),
  output_dir = Sys.getenv(
    "BAYESSPACE_OUTPUT_DIR",
    "results/spatial_compare/BayesSpace"
  ),
  slices = character(),
  nrep = as.integer(Sys.getenv("BAYESSPACE_NREP", "10000")),
  burn_in = as.integer(Sys.getenv("BAYESSPACE_BURN_IN", "1000")),
  seed = 123L
) {
  if (is.na(nrep) || is.na(burn_in) || burn_in < 0L || nrep <= burn_in) {
    stop("Expected 0 <= BAYESSPACE_BURN_IN < BAYESSPACE_NREP.")
  }
  if (!dir.exists(datadir)) {
    stop("DLPFC directory not found: ", datadir)
  }
  if (!length(slices)) {
    slices <- basename(list.dirs(datadir, recursive = FALSE))
  }
  if (!length(slices) || anyDuplicated(slices)) {
    stop("Provide at least one slice ID, with no duplicates.")
  }
  if (!requireNamespace("BayesSpace", quietly = TRUE)) {
    stop(
      'Install BayesSpace with BiocManager::install("BayesSpace") before running.'
    )
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  label_list <- setNames(vector("list", length(slices)), slices)
  metrics <- vector("list", length(slices))

  for (i in seq_along(slices)) {
    s <- slices[[i]]
    slice_dir <- file.path(datadir, s)
    metadata <- read.delim(file.path(slice_dir, "metadata.tsv"))
    required <- c("barcode", "row", "col", "layer_guess")
    if (!all(required %in% names(metadata))) {
      stop(s, ": metadata.tsv must contain ", paste(required, collapse = ", "))
    }
    counts <- Seurat::Read10X_h5(
      file.path(slice_dir, "filtered_feature_bc_matrix.h5")
    )
    if (is.list(counts)) {
      counts <- counts[["Gene Expression"]]
    }
    if (
      is.null(counts) ||
        anyNA(metadata$barcode) ||
        any(!nzchar(metadata$barcode)) ||
        anyDuplicated(metadata$barcode) ||
        !setequal(metadata$barcode, colnames(counts))
    ) {
      stop(s, ": expected matching, unique barcodes in counts and metadata.tsv")
    }

    # The downstream comparison combines spot labels in metadata.tsv order.
    rownames(metadata) <- metadata$barcode
    counts <- counts[, metadata$barcode, drop = FALSE]
    truth <- trimws(as.character(metadata$layer_guess))
    scored <- !is.na(truth) & nzchar(truth)
    q <- length(unique(truth[scored]))
    if (q < 2L || q >= ncol(counts)) {
      stop(s, ": invalid reference cluster count: ", q)
    }
    if (
      any(!is.finite(metadata$row)) ||
        any(!is.finite(metadata$col)) ||
        anyDuplicated(metadata[c("row", "col")])
    ) {
      stop(s, ": invalid Visium array coordinates")
    }

    # BayesSpace uses array coordinates (not tissue-image pixel positions).
    metadata$array_row <- metadata$row
    metadata$array_col <- metadata$col
    sce <- SingleCellExperiment::SingleCellExperiment(
      assays = list(counts = counts),
      colData = S4Vectors::DataFrame(metadata)
    )

    message(s, ": ", ncol(sce), " spots, q = ", q)
    set.seed(seed)
    start <- proc.time()[["elapsed"]]
    sce <- BayesSpace::spatialPreprocess(
      sce,
      platform = "Visium",
      n.PCs = 15L,
      n.HVGs = 2000L,
      log.normalize = TRUE
    )
    sce <- BayesSpace::spatialCluster(
      sce,
      q = q,
      platform = "Visium",
      d = 15L,
      init.method = "mclust",
      model = "t",
      gamma = 3,
      nrep = nrep,
      burn.in = burn_in,
      save.chain = FALSE
    )
    elapsed <- proc.time()[["elapsed"]] - start

    result <- as.data.frame(SummarizedExperiment::colData(sce))
    result <- result[metadata$barcode, , drop = FALSE]
    pred <- result$spatial.cluster
    if (length(pred) != nrow(metadata) || anyNA(pred)) {
      stop(s, ": BayesSpace did not return a cluster for every spot")
    }
    label_list[[s]] <- setNames(pred, metadata$barcode)
    metrics[[i]] <- data.frame(
      slice = s,
      method = "BayesSpace",
      seed = seed,
      q = q,
      nrep = nrep,
      burn_in = burn_in,
      spots = length(pred),
      scored_spots = sum(scored),
      predicted_clusters = length(unique(pred)),
      ARI = aricode::ARI(truth[scored], pred[scored]),
      NMI = aricode::NMI(truth[scored], pred[scored]),
      elapsed_s = elapsed
    )

    out_slice <- file.path(output_dir, s)
    dir.create(out_slice, recursive = TRUE, showWarnings = FALSE)
    # Keep the row-name column for summarize_spatial.R's read.table().
    write.table(
      result,
      file.path(out_slice, "metadata.tsv"),
      sep = "\t",
      row.names = TRUE,
      col.names = NA,
      quote = FALSE
    )
  }

  saveRDS(label_list, file.path(output_dir, "label_list.rds"))
  write.csv(
    do.call(rbind, metrics),
    file.path(output_dir, "metrics.csv"),
    row.names = FALSE
  )
  invisible(label_list)
}

if (sys.nframe() == 0L) {
  run_bayesspace(slices = commandArgs(trailingOnly = TRUE))
}
