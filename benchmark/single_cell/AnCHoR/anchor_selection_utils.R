required_packages <- c(
  "Seurat", "SeuratObject", "Matrix", "matrixStats", "densityClust",
  "data.table", "aricode", "clue"
)

check_required_packages <- function(packages = required_packages) {
  installed <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (!all(installed)) {
    stop(
      "Missing R packages: ",
      paste(packages[!installed], collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

set_single_threaded_math <- function() {
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1"
  )
  data.table::setDTthreads(1L)
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    RhpcBLASctl::blas_set_num_threads(1L)
    RhpcBLASctl::omp_set_num_threads(1L)
  }
  invisible(TRUE)
}

elapsed_seconds <- function(start_time) {
  unname(proc.time()[["elapsed"]] - start_time)
}

atomic_fwrite <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temp_path <- paste0(path, ".", Sys.getpid(), ".tmp")
  data.table::fwrite(x, temp_path, na = "NA")
  if (!file.rename(temp_path, path)) {
    unlink(temp_path)
    stop("Failed to atomically write: ", path)
  }
  invisible(path)
}

read_gzip_csv <- function(path, header = TRUE) {
  if (!file.exists(path)) stop("File not found: ", path)
  command <- paste("gzip -dc", shQuote(normalizePath(path)))
  data.table::fread(
    cmd = command,
    header = header,
    check.names = FALSE,
    showProgress = FALSE
  )
}

official_anchor_config <- function(n_cells, requested_layers = 10L) {
  layers <- as.integer(requested_layers)
  if (2^(layers + 1L) > n_cells) {
    layers <- as.integer(floor(log2(n_cells)) - 1L)
  }
  if (layers < 1L) stop("Too few cells to select anchors")
  list(layers = layers, n_anchors = as.integer(2^layers))
}

prepare_dataset <- function(
  dataset,
  data_dir,
  cache_dir,
  pca_num = 30L,
  preprocess_seed = 126L,
  force = FALSE
) {
  cache_path <- file.path(cache_dir, paste0(dataset, "_pca.rds"))
  if (file.exists(cache_path) && !force) {
    return(readRDS(cache_path))
  }

  count_path <- file.path(data_dir, dataset, "count_matrix.csv.gz")
  label_path <- file.path(data_dir, dataset, "label.csv.gz")
  start <- proc.time()[["elapsed"]]

  message("[", dataset, "] reading labels")
  label_dt <- read_gzip_csv(label_path, header = FALSE)
  if (ncol(label_dt) != 2L) stop("Label file must have exactly two columns")
  cell_ids <- as.character(label_dt[[1L]])
  truth <- as.character(label_dt[[2L]])
  if (anyDuplicated(cell_ids)) stop("Duplicated cell identifiers in labels")
  if (anyNA(truth)) stop("Missing true labels")

  message("[", dataset, "] reading expression matrix")
  expression_dt <- read_gzip_csv(count_path, header = TRUE)
  if (ncol(expression_dt) - 1L != length(cell_ids)) {
    stop("Expression/label cell counts differ")
  }
  genes <- as.character(expression_dt[[1L]])
  expression_cells <- names(expression_dt)[-1L]
  if (!identical(expression_cells, cell_ids)) {
    stop("Expression columns and label cell identifiers are not identical")
  }
  if (anyDuplicated(genes)) stop("Duplicated gene identifiers")

  dense <- as.matrix(expression_dt[, -1L, with = FALSE])
  storage.mode(dense) <- "double"
  rownames(dense) <- genes
  colnames(dense) <- cell_ids
  rm(expression_dt, label_dt, genes, expression_cells)
  if (anyNA(dense) || !all(is.finite(dense))) {
    stop("Expression matrix contains missing or non-finite values")
  }

  message("[", dataset, "] converting to sparse matrix")
  counts <- Matrix::Matrix(dense, sparse = TRUE)
  rm(dense)
  gc(FALSE)

  metadata <- data.frame(true_label = truth, row.names = cell_ids)
  seu <- Seurat::CreateSeuratObject(
    counts = counts,
    meta.data = metadata,
    project = dataset
  )
  rm(counts, metadata)
  gc(FALSE)

  message("[", dataset, "] AnCHoR preprocessing and PCA")
  seu <- Seurat::NormalizeData(seu, verbose = FALSE)
  seu <- Seurat::FindVariableFeatures(seu, verbose = FALSE)
  seu <- Seurat::ScaleData(seu, verbose = FALSE)
  set.seed(preprocess_seed)
  seu <- Seurat::RunPCA(
    seu,
    npcs = as.integer(pca_num),
    seed.use = as.integer(preprocess_seed),
    verbose = FALSE
  )
  pca <- Seurat::Embeddings(seu, reduction = "pca")[, seq_len(pca_num), drop = FALSE]
  if (!identical(rownames(pca), cell_ids)) stop("PCA cell order changed")
  if (anyNA(pca) || !all(is.finite(pca))) stop("PCA contains invalid values")

  anchor_config <- official_anchor_config(nrow(pca))
  result <- list(
    dataset = dataset,
    pca = unname(as.matrix(pca)),
    cell_ids = cell_ids,
    truth = truth,
    n_cells = nrow(pca),
    n_genes = nrow(seu),
    n_clusters = length(unique(truth)),
    pca_num = as.integer(pca_num),
    anchor_layers = anchor_config$layers,
    n_anchors = anchor_config$n_anchors,
    preprocessing_seconds = elapsed_seconds(start),
    preprocess_seed = as.integer(preprocess_seed)
  )
  rm(seu, pca)
  gc(FALSE)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, cache_path, compress = FALSE)
  result
}

select_anchor_ids <- function(
  pca,
  method,
  n_anchors,
  anchor_layers,
  selection_seed
) {
  method <- match.arg(method, c("BKHK", "Random", "K-Means", "DPC"))
  n_cells <- nrow(pca)
  if (n_anchors >= n_cells) stop("Number of anchors must be smaller than cells")

  if (method == "BKHK") {
    result <- hKM(
      X = t(pca),
      k = anchor_layers,
      seed = as.integer(selection_seed)
    )
    anchors <- select_anchor(
      X = t(pca),
      y = result$y,
      centres = result$centres
    )
  } else if (method == "Random") {
    set.seed(as.integer(selection_seed))
    anchors <- sample.int(n_cells, n_anchors, replace = FALSE)
  } else if (method == "K-Means") {
    set.seed(as.integer(selection_seed))
    fit <- stats::kmeans(
      x = pca,
      centers = n_anchors,
      iter.max = 100L,
      nstart = 1L,
      algorithm = "Lloyd"
    )
    anchors <- integer(n_anchors)
    empty_cluster_ids <- integer()
    for (cluster_id in seq_len(n_anchors)) {
      members <- which(fit$cluster == cluster_id)
      if (!length(members)) {
        empty_cluster_ids <- c(empty_cluster_ids, cluster_id)
        next
      }
      centered <- sweep(
        pca[members, , drop = FALSE],
        MARGIN = 2L,
        STATS = fit$centers[cluster_id, ],
        FUN = "-"
      )
      anchors[cluster_id] <- members[which.min(rowSums(centered^2))]
    }

    if (length(empty_cluster_ids)) {
      # Preserve all non-empty cluster representatives. Fill empty clusters
      # deterministically with cells least covered by current representatives.
      representative <- anchors[fit$cluster]
      min_distance <- rowSums(
        (pca - pca[representative, , drop = FALSE])^2
      )
      min_distance[anchors[anchors > 0L]] <- -Inf
      for (cluster_id in empty_cluster_ids) {
        candidate <- which.max(min_distance)
        if (!length(candidate) || !is.finite(min_distance[candidate])) {
          stop("Unable to repair an empty K-Means cluster")
        }
        anchors[cluster_id] <- candidate
        candidate_distance <- rowSums(
          sweep(pca, 2L, pca[candidate, ], FUN = "-")^2
        )
        min_distance <- pmin(min_distance, candidate_distance)
        min_distance[anchors[anchors > 0L]] <- -Inf
      }
    }
  } else {
    distance <- stats::dist(pca)
    fit <- densityClust::densityClust(
      distance,
      gaussian = TRUE,
      verbose = FALSE
    )
    score <- fit$rho * fit$delta
    if (anyNA(score) || !all(is.finite(score))) stop("Invalid DPC scores")
    anchors <- order(-score, seq_along(score))[seq_len(n_anchors)]
    rm(distance, fit, score)
    gc(FALSE)
  }

  kmeans_empty_clusters_repaired <- if (method == "K-Means") {
    length(empty_cluster_ids)
  } else {
    0L
  }
  anchors <- sort(as.integer(anchors))
  if (length(anchors) != n_anchors || anyDuplicated(anchors)) {
    stop(method, " did not return exactly ", n_anchors, " unique anchors")
  }
  if (any(anchors < 1L | anchors > n_cells)) stop("Invalid anchor indices")
  attr(anchors, "kmeans_empty_clusters_repaired") <- as.integer(
    kmeans_empty_clusters_repaired
  )
  anchors
}

build_anchor_graph <- function(pca, anchors, anchor_quantile = 0.1) {
  non_anchor_ids <- setdiff(seq_len(nrow(pca)), anchors)
  sample_pca <- pca[non_anchor_ids, , drop = FALSE]
  anchor_pca <- pca[anchors, , drop = FALSE]
  bgm <- construct_bipartite_graph(
    sample.matrix = t(sample_pca),
    anchor.matrix = t(anchor_pca),
    quantile_anchor = anchor_quantile,
    k = NULL,
    method = "cosine"
  )
  if (!identical(dim(bgm), c(length(non_anchor_ids), length(anchors)))) {
    stop("Unexpected bipartite graph dimensions")
  }

  # AnCHoR clips negative cosine similarities to zero. Preserve its graph for
  # valid rows; only a zero-sum row gets a one-hot edge to its best raw-cosine
  # anchor. The same fallback is applied to every anchor-selection method.
  invalid_rows <- which(!apply(bgm, 1L, function(x) all(is.finite(x))) |
    rowSums(bgm, na.rm = TRUE) <= 0)
  if (length(invalid_rows)) {
    raw_cosine <- calc_cosine(
      A = sample_pca[invalid_rows, , drop = FALSE],
      B = anchor_pca
    )
    if (is.null(dim(raw_cosine))) {
      raw_cosine <- matrix(raw_cosine, nrow = length(invalid_rows))
    }
    for (i in seq_along(invalid_rows)) {
      scores <- raw_cosine[i, ]
      scores[!is.finite(scores)] <- -Inf
      if (!any(is.finite(scores))) stop("Cannot determine a fallback anchor")
      bgm[invalid_rows[i], ] <- 0
      bgm[invalid_rows[i], which.max(scores)] <- 1
    }
  }
  if (anyNA(bgm) || !all(is.finite(bgm))) stop("Invalid bipartite graph")
  list(
    bgm = bgm,
    non_anchor_ids = non_anchor_ids,
    fallback_cells = length(invalid_rows),
    fallback_rate = length(invalid_rows) / length(non_anchor_ids)
  )
}

anchor_optimize_stable <- function(B, U0, relative_tolerance = 1e-10) {
  m <- ncol(B)
  U <- U0
  aa <- colSums(U)
  label <- apply(U, 1L, which.max)
  BBB <- 2 * (t(B) %*% B)
  XX <- diag(BBB) / 2
  BBUU <- BBB %*% U

  clamp_count <- 0L
  min_raw_term <- Inf
  enforce_nonnegative <- function(x, context) {
    if (!all(is.finite(x))) stop("Non-finite optimizer term in ", context)
    scale <- max(1, max(abs(x)))
    tolerance <- relative_tolerance * scale
    current_min <- min(x)
    min_raw_term <<- min(min_raw_term, current_min)
    if (current_min < -tolerance) {
      stop(
        "Materially negative optimizer term in ", context,
        ": minimum=", format(current_min, digits = 16),
        ", tolerance=", format(tolerance, digits = 6)
      )
    }
    clamp_count <<- clamp_count + sum(x < 0)
    pmax(x, 0)
  }

  ybby <- enforce_nonnegative(diag(t(U) %*% BBUU / 2), "initial ybby")
  obj <- sum(sqrt(ybby))

  for (iter in 1:30) {
    for (i in seq_len(m)) {
      mm <- label[i]
      if (aa[mm] == 1) next

      V2 <- enforce_nonnegative(
        ybby + (BBUU[i, ] + XX[i]) * (1 - U[i, ]),
        "V2"
      )
      V1 <- enforce_nonnegative(
        ybby - (BBUU[i, ] - XX[i]) * U[i, ],
        "V1"
      )
      delta <- sqrt(V2) - sqrt(V1)
      q <- which.max(delta)
      if (!length(q) || is.na(q)) stop("Optimizer produced no valid update")

      if (mm != q) {
        aa[q] <- aa[q] + 1
        aa[mm] <- aa[mm] - 1
        ybby[mm] <- V1[mm]
        ybby[q] <- V2[q]
        U[i, mm] <- 0
        U[i, q] <- 1
        label[i] <- q
        BBUU[, mm] <- BBUU[, mm] - BBB[, i]
        BBUU[, q] <- BBUU[, q] + BBB[, i]
      }
    }

    ybby <- enforce_nonnegative(ybby, "objective ybby")
    objective <- sum(sqrt(ybby))
    if (!is.finite(objective)) stop("Non-finite optimization objective")
    obj <- c(obj, objective)
    if (iter > 1 && abs(obj[iter + 1] - obj[iter]) < 1e-6) break
  }

  FM <- B %*% U
  y <- apply(FM, 1L, which.max)
  membership <- matrixStats::rowMaxs(FM)
  list(
    y = y,
    label = label,
    U = U,
    iter = iter,
    obj = obj,
    FM = FM,
    p = membership,
    optimizer_clamp_count = as.integer(clamp_count),
    optimizer_min_raw_term = if (is.finite(min_raw_term)) min_raw_term else NA_real_
  )
}

initial_anchor_labels <- function(n_anchors, n_clusters, optimization_seed) {
  set.seed(as.integer(optimization_seed))
  factor(sample(
    x = seq_len(n_clusters),
    size = n_anchors,
    replace = TRUE
  ))
}

evaluate_prediction <- function(truth, prediction) {
  c(
    ari = calc_ari(truth, prediction),
    nmi = calc_nmi(truth, prediction),
    ami = calc_ami(truth, prediction),
    accuracy = calc_accuracy(truth, prediction),
    purity = calc_purity(truth, prediction)
  )
}

optimize_and_evaluate <- function(
  bgm,
  non_anchor_ids,
  anchors,
  truth,
  n_clusters,
  optimization_seed
) {
  labels <- initial_anchor_labels(length(anchors), n_clusters, optimization_seed)
  label_matrix <- stats::model.matrix(~ labels - 1L)
  optimize_start <- proc.time()[["elapsed"]]
  result <- anchor_optimize_stable(bgm, label_matrix)
  optimization_seconds <- elapsed_seconds(optimize_start)

  prediction <- integer(length(truth))
  prediction[non_anchor_ids] <- result$y
  prediction[anchors] <- result$label
  metrics <- evaluate_prediction(truth, prediction)
  list(
    metrics = metrics,
    optimization_seconds = optimization_seconds,
    iterations = as.integer(result$iter),
    n_predicted_clusters = length(unique(prediction)),
    optimizer_clamp_count = result$optimizer_clamp_count,
    optimizer_min_raw_term = result$optimizer_min_raw_term
  )
}

base_result_row <- function(input, method, repeat_id, config) {
  data.frame(
    dataset = input$dataset,
    method = method,
    repeat_id = as.integer(repeat_id),
    n_cells = input$n_cells,
    n_clusters = input$n_clusters,
    pca_num = input$pca_num,
    anchor_layers = input$anchor_layers,
    n_anchors = input$n_anchors,
    anchor_quantile = config$anchor_quantile,
    selection_seed = if (method == "DPC") NA_integer_ else config$selection_seeds[repeat_id],
    optimization_seed = config$optimization_seeds[repeat_id],
    ari = NA_real_,
    nmi = NA_real_,
    ami = NA_real_,
    accuracy = NA_real_,
    purity = NA_real_,
    selection_seconds = NA_real_,
    graph_seconds = NA_real_,
    optimization_seconds = NA_real_,
    downstream_seconds = NA_real_,
    total_seconds = NA_real_,
    iterations = NA_integer_,
    n_predicted_clusters = NA_integer_,
    fallback_cells = NA_integer_,
    fallback_rate = NA_real_,
    optimizer_clamp_count = NA_integer_,
    optimizer_min_raw_term = NA_real_,
    kmeans_empty_clusters_repaired = 0L,
    selection_reused = method == "DPC",
    graph_reused = method == "DPC",
    status = "failed",
    error_message = NA_character_,
    stringsAsFactors = FALSE
  )
}

run_one_stochastic <- function(input, method, repeat_id, config) {
  row <- base_result_row(input, method, repeat_id, config)
  tryCatch({
    selection_start <- proc.time()[["elapsed"]]
    anchors <- select_anchor_ids(
      pca = input$pca,
      method = method,
      n_anchors = input$n_anchors,
      anchor_layers = input$anchor_layers,
      selection_seed = config$selection_seeds[repeat_id]
    )
    row$selection_seconds <- elapsed_seconds(selection_start)
    row$kmeans_empty_clusters_repaired <- as.integer(
      attr(anchors, "kmeans_empty_clusters_repaired")
    )

    graph_start <- proc.time()[["elapsed"]]
    graph <- build_anchor_graph(input$pca, anchors, config$anchor_quantile)
    row$graph_seconds <- elapsed_seconds(graph_start)
    row$fallback_cells <- graph$fallback_cells
    row$fallback_rate <- graph$fallback_rate
    optimized <- optimize_and_evaluate(
      bgm = graph$bgm,
      non_anchor_ids = graph$non_anchor_ids,
      anchors = anchors,
      truth = input$truth,
      n_clusters = input$n_clusters,
      optimization_seed = config$optimization_seeds[repeat_id]
    )
    row[c("ari", "nmi", "ami", "accuracy", "purity")] <- as.list(optimized$metrics)
    row$optimization_seconds <- optimized$optimization_seconds
    row$downstream_seconds <- row$graph_seconds + row$optimization_seconds
    row$total_seconds <- row$selection_seconds + row$downstream_seconds
    row$iterations <- optimized$iterations
    row$n_predicted_clusters <- optimized$n_predicted_clusters
    row$optimizer_clamp_count <- optimized$optimizer_clamp_count
    row$optimizer_min_raw_term <- optimized$optimizer_min_raw_term
    row$status <- "success"
    row$error_message <- NA_character_
    row
  }, error = function(error) {
    row$error_message <- conditionMessage(error)
    row
  })
}

parallel_lapply <- function(X, FUN, workers) {
  workers <- max(1L, min(as.integer(workers), length(X)))
  if (workers == 1L) return(lapply(X, FUN))
  if (.Platform$OS.type != "unix") {
    stop("This experiment expects Linux fork-based parallelism")
  }
  parallel::mclapply(
    X,
    FUN,
    mc.cores = workers,
    mc.preschedule = FALSE,
    mc.set.seed = FALSE
  )
}

run_stochastic_repeats <- function(input, method, repeat_ids, config, workers) {
  results <- parallel_lapply(
    repeat_ids,
    function(repeat_id) {
      set_single_threaded_math()
      run_one_stochastic(input, method, repeat_id, config)
    },
    workers = workers
  )
  data.table::rbindlist(results, fill = TRUE)
}

run_dpc_repeats <- function(input, repeat_ids, config, workers) {
  template_rows <- lapply(
    repeat_ids,
    function(repeat_id) base_result_row(input, "DPC", repeat_id, config)
  )
  selection_start <- proc.time()[["elapsed"]]
  selected <- tryCatch(
    select_anchor_ids(
      pca = input$pca,
      method = "DPC",
      n_anchors = input$n_anchors,
      anchor_layers = input$anchor_layers,
      selection_seed = NA_integer_
    ),
    error = identity
  )
  selection_seconds <- elapsed_seconds(selection_start)
  if (inherits(selected, "error")) {
    return(data.table::rbindlist(lapply(template_rows, function(row) {
      row$selection_seconds <- selection_seconds
      row$error_message <- conditionMessage(selected)
      row
    }), fill = TRUE))
  }

  graph_start <- proc.time()[["elapsed"]]
  graph <- tryCatch(
    build_anchor_graph(input$pca, selected, config$anchor_quantile),
    error = identity
  )
  graph_seconds <- elapsed_seconds(graph_start)
  if (inherits(graph, "error")) {
    return(data.table::rbindlist(lapply(template_rows, function(row) {
      row$selection_seconds <- selection_seconds
      row$graph_seconds <- graph_seconds
      row$error_message <- conditionMessage(graph)
      row
    }), fill = TRUE))
  }

  results <- parallel_lapply(
    repeat_ids,
    function(repeat_id) {
      set_single_threaded_math()
      row <- base_result_row(input, "DPC", repeat_id, config)
      row$selection_seconds <- selection_seconds
      row$graph_seconds <- graph_seconds
      row$fallback_cells <- graph$fallback_cells
      row$fallback_rate <- graph$fallback_rate
      tryCatch({
        optimized <- optimize_and_evaluate(
          bgm = graph$bgm,
          non_anchor_ids = graph$non_anchor_ids,
          anchors = selected,
          truth = input$truth,
          n_clusters = input$n_clusters,
          optimization_seed = config$optimization_seeds[repeat_id]
        )
        row[c("ari", "nmi", "ami", "accuracy", "purity")] <- as.list(optimized$metrics)
        row$optimization_seconds <- optimized$optimization_seconds
        row$downstream_seconds <- graph_seconds + row$optimization_seconds
        row$total_seconds <- selection_seconds + row$downstream_seconds
        row$iterations <- optimized$iterations
        row$n_predicted_clusters <- optimized$n_predicted_clusters
        row$optimizer_clamp_count <- optimized$optimizer_clamp_count
        row$optimizer_min_raw_term <- optimized$optimizer_min_raw_term
        row$status <- "success"
        row$error_message <- NA_character_
        row
      }, error = function(error) {
        row$error_message <- conditionMessage(error)
        row
      })
    },
    workers = workers
  )
  data.table::rbindlist(results, fill = TRUE)
}

choose_workers <- function(n_cells, max_workers = 20L) {
  workers <- if (n_cells < 5000L) {
    20L
  } else if (n_cells < 10000L) {
    16L
  } else if (n_cells < 18000L) {
    10L
  } else {
    8L
  }
  min(as.integer(max_workers), workers)
}

merge_method_results <- function(old, new) {
  combined <- data.table::rbindlist(list(old, new), fill = TRUE)
  if (!nrow(combined)) return(combined)
  data.table::setorder(combined, repeat_id)
  combined <- combined[!duplicated(repeat_id, fromLast = TRUE)]
  combined[]
}
