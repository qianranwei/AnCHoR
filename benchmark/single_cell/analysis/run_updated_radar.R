benchmark <- function() {
  root <- "/home/data/weiqianran/projects/anchor"
  prior <- file.path(root, "anchor-rare-adaptive-20seeds-d78371f21a45")
  stopifnot(identical(getwd(), root), identical(normalizePath(prior), prior))
  prior_file <- function(name) {
    path <- file.path(prior, name)
    stopifnot(identical(normalizePath(path, mustWork = TRUE), path))
    path
  }
  run_dir <- tempfile("anchor-radar-seed130-", tmpdir = root)
  stopifnot(dir.create(run_dir, mode = "0700"))
  message("RUN_DIR ", run_dir)
  cat("RUN_STARTED ", basename(run_dir), "\n", sep = "")
  flush.console()
  scratch <- tempfile("build-", tmpdir = run_dir)
  stopifnot(dir.create(scratch, mode = "0700"))
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  bundle <- file.path(run_dir, "AnCHoR-source.tar.gz")
  writeBin(base64enc::base64decode("PACKAGE_PAYLOAD"), bundle)
  utils::untar(bundle, exdir = scratch)
  lib <- file.path(scratch, "library")
  stopifnot(dir.create(lib))
  installed <- system2(file.path(R.home("bin"), "R"),
                       c("CMD", "INSTALL", paste0("--library=", shQuote(lib)),
                         shQuote(file.path(scratch, "AnCHoR-main"))))
  stopifnot(installed == 0L)
  .libPaths(c(lib, .libPaths()))
  # Reuse the exact Dataset17 loader from the paired benchmark.
  lines <- readLines(prior_file("run_fixed.R"), warn = FALSE)
  cut <- which(startsWith(lines, "# Unmatched reference rows"))
  stopifnot(length(cut) == 1L)
  shared <- new.env(parent = environment())
  eval(parse(text = lines[seq_len(cut - 1L)]), envir = shared)
  stopifnot(length(shared$datasets) == 17L, identical(shared$seeds, 123:142),
            shared$pca_num == 40L, shared$quantile == 0.2)
  workers <- 8L

  seed <- 130L
  source(file.path(scratch, "metric_functions.R"), local = TRUE)
  source(file.path(scratch, "plot_radar.R"), local = TRUE)
  legacy <- readRDS(file.path(scratch, "metrics.rds"))
  coords <- data.table::fread(file.path(scratch, "umap_points.csv"))
  reference <- data.table::fread(file.path(scratch, "seed130.csv"))
  stopifnot(length(unique(coords$dataset)) == 17L, setequal(reference$dataset, shared$datasets),
            all(reference$current_seed == seed))
  axis_names <- c("ARI", "NMI", "AMI", "Accuracy", "Purity", "Silhouette")
  methods <- c("ANCHOR", "CIDR", "dropClust", "GiniClust3", "SC3", "scSHC", "scSimGCL", "Seurat", "CHOIR")
  if ("scFCAG" %in% dimnames(legacy)[[2L]]) {
    dimnames(legacy)[[2L]][dimnames(legacy)[[2L]] == "scFCAG"] <- "ANCHOR"
  }

  run_dataset <- function(d) {
    message("START ", d)
    prepared <- shared$read_dataset(d)
    truth <- prepared$truth
    uv <- coords[dataset == d]
    stopifnot(length(truth) == nrow(uv), !anyNA(truth),
              isTRUE(all.equal(aricode::ARI(truth, uv$truth), 1)))
    model <- suppressMessages(AnCHoR::AnCHoR_cluster(
      prepared$object, n.clusters = length(unique(truth)), seed = seed,
      pca_num = shared$pca_num, anchor_quantile = shared$quantile
    ))
    pred <- model$AnCHoR_cluster
    old <- reference[dataset == d]
    ari <- calc_ari(truth, pred)
    nmi <- calc_nmi(truth, pred)
    stopifnot(!anyNA(pred), isTRUE(all.equal(ari, old$ari_current, tolerance = 1e-10)),
              isTRUE(all.equal(nmi, old$nmi_current, tolerance = 1e-10)))

    # Vector PDFs round point positions and map x and y separately. Fit their
    # relative scale using four legacy scores, then check five held-out methods.
    normalized <- scale(as.matrix(uv[, .(x, y)]), scale = FALSE)
    normalized <- sweep(normalized, 2L, apply(normalized, 2L, sd), "/")
    original <- legacy[d, methods, "Silhouette"]
    fit_methods <- c("ANCHOR", "CIDR", "SC3", "Seurat")
    held_out <- setdiff(methods, fit_methods)
    # Per-axis squared distances averaged over each cluster, so changing the
    # scale during calibration only changes the contribution from the y axis.
    squared_distances <- function(clusters) {
      index <- as.integer(factor(clusters))
      size <- tabulate(index)
      centroid <- rowsum(normalized, index) / size
      second_moment <- rowsum(normalized^2, index) / size
      distances <- lapply(1:2, function(j) {
        sweep(-2 * tcrossprod(normalized[, j], centroid[, j]),
              2L, second_moment[, j], "+") + normalized[, j]^2
      })
      list(x = distances[[1L]], y = distances[[2L]],
           own = cbind(seq_along(index), index))
    }
    # RMS approximation used by bluster::approxSilhouette.
    silhouette <- function(distance, log_scale) {
      rms <- sqrt(pmax(distance$x + exp(2 * log_scale) * distance$y, 0))
      within <- rms[distance$own]
      rms[distance$own] <- Inf
      between <- matrixStats::rowMins(rms)
      mean((between - within) / pmax(within, between))
    }
    archived_distances <- lapply(uv[, ..methods], squared_distances)
    estimate <- function(log_scale, selected) {
      vapply(archived_distances[selected], silhouette, numeric(1), log_scale = log_scale)
    }
    loss <- function(log_scale) {
      sum((estimate(log_scale, fit_methods) - original[fit_methods])^2)
    }
    grid <- seq(-3, 3, length.out = 15L)
    best <- which.min(vapply(grid, loss, numeric(1)))
    scale_fit <- stats::optimize(loss, grid[pmax(1L, best - 1L):pmin(length(grid), best + 1L)],
                                 tol = 1e-6)$minimum
    estimated <- estimate(scale_fit, methods)
    holdout_error <- max(abs(estimated[held_out] - original[held_out]))
    max_error <- max(abs(estimated - original))
    message("DONE ", d, " silhouette max error ", signif(max_error, 5),
            " holdout ", signif(holdout_error, 5))
    data.frame(dataset = d, seed = seed, ARI = ari, NMI = nmi, AMI = calc_ami(truth, pred),
               Accuracy = calc_accuracy(truth, pred), Purity = calc_purity(truth, pred),
               Silhouette = silhouette(squared_distances(pred), scale_fit),
               silhouette_axis_ratio = exp(scale_fit),
               silhouette_max_replay_error = max_error, silhouette_holdout_error = holdout_error)
  }
  sizes <- vapply(shared$datasets, function(d) file.size(shared$input_path(d, "count_matrix.csv.gz")), numeric(1))
  ds <- shared$datasets[order(sizes, decreasing = TRUE)]
  parts <- parallel::mclapply(ds, function(d) {
    tryCatch(run_dataset(d), error = function(e) {
      message("DATASET_ERROR ", d, " ", conditionMessage(e))
      NULL
    })
  }, mc.cores = workers, mc.set.seed = FALSE, mc.preschedule = FALSE)
  complete <- Filter(is.data.frame, parts)
  stopifnot(length(complete) > 0L)
  metrics <- data.table::rbindlist(complete)
  data.table::setorder(metrics, dataset)
  stopifnot(nrow(metrics) == 17L, !anyDuplicated(metrics$dataset))
  data.table::fwrite(metrics, file.path(run_dir, "anchor_radar_seed130_dataset_metrics.csv"))
  stopifnot(max(metrics$silhouette_max_replay_error) <= 0.002)
  methods_mean <- plot_updated_radar(legacy, metrics, run_dir)
  data.table::fwrite(data.frame(method = rownames(methods_mean), methods_mean, row.names = NULL),
                     file.path(run_dir, "metrics_radar_updated_seed130_means.csv"))
  result_files <- c("anchor_radar_seed130_dataset_metrics.csv",
                    "metrics_radar_updated_seed130_means.csv",
                    "metrics_radar_updated_seed130.pdf", "metrics_radar_updated_seed130.png")
  result_bundle <- file.path(run_dir, "metrics.tar.gz")
  original_wd <- setwd(run_dir)
  utils::tar(result_bundle, result_files, compression = "gzip")
  setwd(original_wd)
  cat("OUT_DIR ", basename(run_dir), "\n", sep = "")
  cat("BUNDLE ", base64enc::base64encode(result_bundle, linewidth = 0L), "\n", sep = "")
}
benchmark()
