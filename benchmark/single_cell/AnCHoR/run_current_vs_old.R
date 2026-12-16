benchmark <- function() {
  root <- "/home/data/weiqianran/projects/anchor"
  prior <- file.path(root, "anchor-rare-adaptive-20seeds-d78371f21a45")
  stopifnot(identical(getwd(), root), identical(normalizePath(prior), prior))
  prior_file <- function(name) {
    path <- file.path(prior, name)
    stopifnot(identical(normalizePath(path, mustWork = TRUE), path))
    path
  }
  run_dir <- tempfile("anchor-current-vs-old-", tmpdir = root)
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
  seeds <- shared$seeds

  legacy <- readRDS(file.path(scratch, "old_plot_metrics.rds"))
  labels <- dimnames(legacy)
  old_name <- labels[[2L]][toupper(labels[[2L]]) %in% c("ANCHOR", "SCFCAG")]
  stopifnot(length(old_name) == 1L, setequal(labels[[1L]], shared$datasets))
  old <- data.table::data.table(dataset = shared$datasets,
                                ari = as.vector(legacy[shared$datasets, old_name, "ARI"]),
                                nmi = as.vector(legacy[shared$datasets, old_name, "NMI"]))
  stopifnot(all(is.finite(old$ari)), all(is.finite(old$nmi)))
  data.table::fwrite(old, file.path(run_dir, "old_plot_metrics.csv"))
  parts_dir <- file.path(run_dir, "dataset_parts")
  stopifnot(dir.create(parts_dir))

  run_dataset <- function(d) {
    message("START ", d)
    prepared <- shared$read_dataset(d)
    truth <- prepared$truth
    stopifnot(identical(colnames(prepared$object), prepared$ids), !anyNA(truth))
    target <- length(unique(truth))
    budget <- 2^AnCHoR:::resolve_bkhk_layers(length(truth))
    results <- lapply(seeds, function(seed) {
      model <- suppressMessages(AnCHoR::AnCHoR_cluster(
        prepared$object, n.clusters = target, seed = seed,
        pca_num = shared$pca_num, anchor_quantile = shared$quantile
      ))
      fit <- model@tools[["AnCHoR"]]
      pred <- model$AnCHoR_cluster
      stopifnot(length(pred) == length(truth), !anyNA(pred), all(is.finite(fit$obj)),
                fit$parameters$optimizer == "coordinate_descent",
                fit$parameters$initialization == "spectral",
                fit$parameters$anchor_method == "BKHK_density",
                fit$parameters$objective == "anchor_degree",
                sum(model$is_anchor) == budget,
                fit$parameters$initialized_clusters == min(target, budget))
      data.frame(dataset = d, seed = seed, cells = length(truth), anchors = budget,
                 target_clusters = target, predicted_clusters = nlevels(pred),
                 ari = aricode::ARI(truth, pred), nmi = aricode::NMI(truth, pred))
    })
    result <- data.table::rbindlist(results)
    data.table::fwrite(result, file.path(parts_dir, paste0(d, ".csv")))
    message("DONE ", d, " ", nrow(result), "/20")
    result
  }

  config <- data.frame(workers, pca_num = shared$pca_num, quantile = shared$quantile,
                       seeds = paste(seeds, collapse = ","), anchor_method = "BKHK_density",
                       anchor_layers = "automatic", distance = "cosine", objective = "anchor_degree",
                       initialization = "spectral", optimizer = "coordinate_descent",
                       old_plot_source = "results/compare/metrics.rds", old_method = old_name,
                       R = as.character(getRversion()), Seurat = as.character(packageVersion("Seurat")))
  data.table::fwrite(config, file.path(run_dir, "config.csv"))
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
  data.table::setorder(metrics, dataset, seed)
  data.table::fwrite(metrics, file.path(run_dir, "run_metrics.csv"))
  stopifnot(nrow(metrics) == 340L, !anyDuplicated(metrics[, .(dataset, seed)]),
            all(is.finite(metrics$ari)), all(is.finite(metrics$nmi)))
  result_files <- c("config.csv", "run_metrics.csv", "old_plot_metrics.csv")
  result_bundle <- file.path(run_dir, "metrics.tar.gz")
  original_wd <- setwd(run_dir)
  utils::tar(result_bundle, result_files, compression = "gzip")
  setwd(original_wd)
  cat("OUT_DIR ", basename(run_dir), "\n", sep = "")
  cat("BUNDLE ", base64enc::base64encode(result_bundle, linewidth = 0L), "\n", sep = "")
}
benchmark()
