library(AnCHoR)

root <- "/home/data/weiqianran/projects/anchor"
data_root <- "/home/data/weiqianran/data/strna/dlpfc"
run_dir <- getwd()
stopifnot(identical(dirname(dirname(run_dir)), root),
          startsWith(basename(dirname(run_dir)), "dlpfc-neighbor-fusion-"),
          basename(run_dir) %in% c("smoke", "full"),
          identical(normalizePath(run_dir), run_dir), requireNamespace("aricode"))

slices <- c(151507:151510, 151669:151676)
seeds <- 123:132
workers <- 8L
pca_num <- 30L
anchor_quantile <- 0.1
refine_num <- 30L
args <- commandArgs(trailingOnly = TRUE)
experiment_modes <- c("sensitivity", "two-rings", "two-rings-40-40-20", "coarse-grid", "feature-space")
stopifnot(all(args %in% c("smoke", experiment_modes)),
          !anyDuplicated(args),
          sum(args %in% experiment_modes) <= 1L)
coarse <- "coarse-grid" %in% args
feature_space <- "feature-space" %in% args
two_rings <- coarse || any(args %in% c("two-rings", "two-rings-40-40-20"))
ring_weights <- if ("two-rings-40-40-20" %in% args) {
  c(self = 0.40, first = 0.40, second = 0.20)
} else {
  c(self = 0.50, first = 0.40, second = 0.10)
}
stopifnot(abs(sum(ring_weights) - 1) < 1e-12)
ring_method <- paste0("two_rings_", paste(round(100 * ring_weights), collapse = "_"))
weights <- if ("sensitivity" %in% args) {
  sort(c(seq(0, 1, by = 0.1), 0.25, 0.75))
} else if (two_rings) {
  c(0, 0.50, sum(ring_weights[c("first", "second")]))
} else {
  c(0, 0.25, 0.50)
}
methods <- c("self_only", sprintf("neighbor_%02d", as.integer(round(100 * weights[-1L]))))
if (two_rings) methods[3L] <- ring_method
if (coarse) {
  workers <- 20L
  archived_runs <- c(
    two_rings_50_40_10 = "dlpfc-neighbor-fusion-two-rings-20261215-d3fdf3f9",
    two_rings_40_40_20 = "dlpfc-neighbor-fusion-two-rings-40-40-20-20261215-d346cb2c"
  )
  grid <- expand.grid(second = c(0, 10, 20, 30), self = c(30, 40, 50))
  grid$first <- 100 - grid$self - grid$second
  grid$method <- sprintf("two_rings_%d_%d_%d", grid$self, grid$first, grid$second)
  grid$source_run <- unname(archived_runs[grid$method])
  grid$source_run[is.na(grid$source_run)] <- basename(dirname(run_dir))
  compute <- subset(grid, !method %in% names(archived_runs))
  methods <- compute$method
  weights <- (compute$first + compute$second) / 100
}
if (feature_space) {
  feature_arms <- data.frame(
    method = c("neighbor_50", "expression_expression"),
    self_view = c("pca", "expression"),
    neighbor_view = c("pca", "expression")
  )
  methods <- feature_arms$method
  weights <- rep(0.5, nrow(feature_arms))
}
smoke <- "smoke" %in% args
if (smoke) {
  slices <- slices[1L]
  seeds <- seeds[1L]
  workers <- 1L
}

first_offsets <- rbind(c(0L, -2L), c(0L, 2L), c(-1L, -1L),
                       c(-1L, 1L), c(1L, -1L), c(1L, 1L))
second_offsets <- rbind(cbind(0L, c(-4L, 4L)),
                        as.matrix(expand.grid(c(-1L, 1L), c(-3L, 3L))),
                        as.matrix(expand.grid(c(-2L, 2L), c(-2L, 0L, 2L))))

ring_neighbors <- function(row, col, offsets) {
  slot <- paste(row, col)
  stopifnot(all(is.finite(row)), all(is.finite(col)), !anyDuplicated(slot))
  neighbors <- vapply(seq_len(nrow(offsets)), function(i) {
    match(paste(row + offsets[i, 1L], col + offsets[i, 2L]), slot)
  }, integer(length(row)))
  links <- which(!is.na(neighbors), arr.ind = TRUE)
  source <- links[, 1L]
  destination <- neighbors[links]
  n <- length(row)
  degree <- tabulate(source, nbins = n)
  adjacency <- Matrix::sparseMatrix(i = source, j = destination, x = 1,
                                    dims = c(n, n))
  stopifnot(all(source != destination),
            Matrix::nnzero(adjacency - Matrix::t(adjacency)) == 0L)
  list(source = source, destination = destination, degree = degree)
}

average_ring <- function(ring, features, similarity_weighted = FALSE) {
  source <- ring$source
  destination <- ring$destination
  degree <- ring$degree
  n <- nrow(features)
  if (similarity_weighted) {
    # Cosine softmax with unit temperature, normalized independently in each ring.
    norm <- sqrt(rowSums(features^2))
    stopifnot(all(is.finite(norm)), all(norm > 0))
    unit <- features / norm
    similarity <- rowSums(unit[source, , drop = FALSE] * unit[destination, , drop = FALSE])
    weights <- exp(similarity)
    totals <- rowsum(weights, source, reorder = FALSE)
    weights <- weights / totals[match(source, as.integer(rownames(totals))), 1L]
  } else {
    weights <- 1 / degree[source]
  }
  # With an empty ring the branch uses the central spot's features.
  isolated <- which(degree == 0L)
  average <- Matrix::sparseMatrix(
    i = c(source, isolated), j = c(destination, isolated),
    x = c(weights, rep(1, length(isolated))), dims = c(n, n)
  )
  stopifnot(max(abs(Matrix::rowSums(average) - 1)) < 1e-12)
  as.matrix(average %*% features)
}

construct_graph <- function(features, sample, anchors) {
  graph <- AnCHoR:::construct_bipartite_graph(
    sample.matrix = t(features[sample, , drop = FALSE]),
    anchor.matrix = t(features[anchors, , drop = FALSE]),
    quantile_anchor = anchor_quantile, method = "cosine"
  )
  stopifnot(all(is.finite(graph)), all(graph >= 0),
            max(abs(rowSums(graph) - 1)) < 1e-12)
  graph
}

evaluate_slice <- function(slice, slice_seeds) {
  seed_range <- paste(range(slice_seeds), collapse = "-")
  message("START ", slice, " seeds ", seed_range)
  input <- file.path(data_root, slice)
  stopifnot(identical(normalizePath(input), input))
  st <- Seurat::Load10X_Spatial(input)
  metadata <- read.delim(file.path(input, "metadata.tsv"), check.names = FALSE)
  positions <- read.csv(file.path(input, "spatial", "tissue_positions_list.csv"),
                        header = FALSE, col.names = c("barcode", "in_tissue",
                        "array_row", "array_col", "pixel_row", "pixel_col"))
  ids <- colnames(st)
  stopifnot(!anyDuplicated(metadata$barcode), !anyDuplicated(positions$barcode),
            all(ids %in% metadata$barcode), all(ids %in% positions$barcode))
  truth <- trimws(metadata$layer_guess[match(ids, metadata$barcode)])
  labeled <- !is.na(truth) & nzchar(truth)
  target <- length(unique(truth[labeled]))
  positions <- positions[match(ids, positions$barcode), ]
  stopifnot(all(positions$in_tissue == 1L), target %in% c(5L, 7L))
  ring <- ring_neighbors(positions$array_row, positions$array_col, first_offsets)
  stopifnot(max(ring$degree) == 6L, min(ring$degree) < 6L)
  coordinates <- as.matrix(Seurat::GetTissueCoordinates(st)[, 1:2, drop = FALSE])
  stopifnot(identical(rownames(coordinates), ids), all(is.finite(coordinates)))

  st <- Seurat::NormalizeData(st, verbose = FALSE)
  st <- Seurat::FindVariableFeatures(st, verbose = FALSE)
  st <- Seurat::ScaleData(st, verbose = FALSE)
  st <- Seurat::RunPCA(st, verbose = FALSE)
  own <- Seurat::Embeddings(st, "pca")[, seq_len(pca_num), drop = FALSE]
  stopifnot(identical(rownames(own), ids))
  if (!coarse) neighborhood <- average_ring(ring, own)
  if (feature_space) {
    genes <- rownames(Seurat::Loadings(st, "pca"))
    log_data <- SeuratObject::LayerData(st, assay = Seurat::DefaultAssay(st), layer = "data")
    stopifnot(length(genes) >= pca_num, all(genes %in% rownames(log_data)))
    own_expression <- as.matrix(t(log_data[genes, ids, drop = FALSE]))
    stopifnot(identical(rownames(own_expression), ids),
              all(rowSums(own_expression^2) > 0))
    neighbor_expression <- average_ring(ring, own_expression)
    stopifnot(all(rowSums(neighbor_expression^2) > 0))
  }
  if (two_rings) {
    second <- ring_neighbors(positions$array_row, positions$array_col, second_offsets)
    stopifnot(max(second$degree) == 12L, min(second$degree) < 12L,
              !any(paste(ring$source, ring$destination) %in%
                     paste(second$source, second$destination)))
    weighted_first <- average_ring(ring, own, similarity_weighted = TRUE)
    weighted_second <- average_ring(second, own, similarity_weighted = TRUE)
  }
  features_by_spot <- t(own)

  # Cache the existing refinement neighbor ordering for all fits on this slice.
  distance <- as.matrix(stats::dist(coordinates))
  refine_neighbors <- vapply(seq_along(ids), function(i) {
    order(distance[i, ])[seq_len(refine_num)]
  }, integer(refine_num))
  rm(distance)

  labels <- data.frame(barcode = ids, truth = truth, first_ring_degree = ring$degree)
  if (two_rings) labels$second_ring_degree <- second$degree
  anchor_ids <- vector("list", length(slice_seeds))
  names(anchor_ids) <- slice_seeds
  rows <- vector("list", length(slice_seeds) * length(weights))
  for (s in seq_along(slice_seeds)) {
    seed <- slice_seeds[s]
    selected <- AnCHoR:::hKM(features_by_spot, seed = seed)
    anchors <- AnCHoR:::select_anchor(features_by_spot, selected$y, selected$centres)
    anchors <- AnCHoR:::replace_anchors_by_density(features_by_spot, anchors)
    sample <- setdiff(seq_along(ids), anchors)
    anchor_ids[[s]] <- ids[anchors]
    own_graph <- construct_graph(own, sample, anchors)
    if (!coarse) neighbor_graph <- construct_graph(neighborhood, sample, anchors)
    if (feature_space) {
      self_graphs <- list(pca = own_graph,
                          expression = construct_graph(own_expression, sample, anchors))
      neighbor_graphs <- list(pca = neighbor_graph,
                              expression = construct_graph(neighbor_expression, sample, anchors))
    }
    if (two_rings) {
      first_graph <- construct_graph(weighted_first, sample, anchors)
      second_graph <- construct_graph(weighted_second, sample, anchors)
    }
    for (i in seq_along(weights)) {
      lambda <- weights[i]
      message("RUN ", slice, " ", seed, " ", methods[i])
      graph <- if (coarse) {
        (compute$self[i] / 100) * own_graph + (compute$first[i] / 100) * first_graph +
          (compute$second[i] / 100) * second_graph
      } else if (feature_space) {
        (1 - lambda) * self_graphs[[feature_arms$self_view[i]]] +
          lambda * neighbor_graphs[[feature_arms$neighbor_view[i]]]
      } else if (methods[i] == ring_method) {
        ring_weights[["self"]] * own_graph + ring_weights[["first"]] * first_graph +
          ring_weights[["second"]] * second_graph
      } else {
        (1 - lambda) * own_graph + lambda * neighbor_graph
      }
      stopifnot(max(abs(rowSums(graph) - 1)) < 1e-12)
      set.seed(seed)
      opt <- AnCHoR:::anchor_optimize(
        graph, NULL, objective = "anchor_degree", optimizer = "coordinate_descent",
        initialization = "spectral", n_clusters = min(target, length(anchors))
      )
      stopifnot(all(is.finite(opt$obj)), all(rowSums(opt$U) == 1))
      raw <- integer(length(ids))
      raw[sample] <- opt$y
      raw[anchors] <- opt$label
      refined <- apply(refine_neighbors, 2L, function(j) {
        names(which.max(table(raw[j])))
      })
      stopifnot(all(raw > 0L), !anyNA(refined))

      if (smoke && lambda == 0) {
        reference <- AnCHoR::AnCHoR_cluster(
          st, data_type = "st", n.clusters = target, pca_num = pca_num,
          st_nn_means = FALSE, SRIBG = FALSE, seed = seed,
          anchor_quantile = anchor_quantile, refine_label_num = refine_num
        )
        original <- reference@tools[["AnCHoR"]]
        stopifnot(identical(sort(as.integer(anchors)), unname(which(reference$is_anchor))),
                  identical(opt$y, original$y), identical(opt$label, original$label),
                  identical(refined, unname(AnCHoR:::refine_label_knn(
                    coordinates, raw, nnn = refine_num
                  ))))
        message("PASS self-only agrees with the AnCHoR public entry point")
      }

      if (!coarse) {
        key <- paste(methods[i], seed, sep = "_")
        labels[[paste0(key, "_raw")]] <- raw
        labels[[paste0(key, "_refined")]] <- refined
      }
      rows[[(s - 1L) * length(weights) + i]] <- data.frame(
        slice, seed, method = methods[i], neighbor_weight = lambda,
        spots = length(ids), labeled_spots = sum(labeled), anchors = length(anchors),
        target_clusters = target, raw_clusters = length(unique(raw)),
        refined_clusters = length(unique(refined)),
        ari_raw = aricode::ARI(truth[labeled], raw[labeled]),
        nmi_raw = aricode::NMI(truth[labeled], raw[labeled]),
        ari_refined = aricode::ARI(truth[labeled], refined[labeled]),
        nmi_refined = aricode::NMI(truth[labeled], refined[labeled])
      )
      if (feature_space) rows[[(s - 1L) * length(weights) + i]]$genes <- length(genes)
    }
  }
  if (!coarse) {
    saveRDS(list(labels = labels, anchor_ids = anchor_ids),
            file.path("predictions", paste0(slice, ".rds")))
  }
  message("DONE ", slice, " seeds ", seed_range)
  list(
    metrics = do.call(rbind, rows),
    degrees = data.frame(slice, first_ring_degree = 0:6,
                         spots = tabulate(ring$degree + 1L, nbins = 7L)),
    second_degrees = if (two_rings) {
      data.frame(slice, second_ring_degree = 0:12,
                 spots = tabulate(second$degree + 1L, nbins = 13L))
    }
  )
}

if (!coarse) stopifnot(dir.create("predictions"))
jobs <- expand.grid(slice = slices, batch = if (coarse && !smoke) 1:2 else 1L)
seed_batches <- if (coarse && !smoke) list(seeds[1:5], seeds[6:10]) else list(seeds)
parts <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
  slice <- jobs$slice[i]
  tryCatch(evaluate_slice(slice, seed_batches[[jobs$batch[i]]]), error = function(e) {
    message("SLICE_ERROR ", slice, " ", conditionMessage(e))
    NULL
  })
}, mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
stopifnot(all(vapply(parts, is.list, logical(1))))
metrics <- do.call(rbind, lapply(parts, `[[`, "metrics"))
degrees <- unique(do.call(rbind, lapply(parts, `[[`, "degrees")))
metric_names <- c("ari_raw", "nmi_raw", "ari_refined", "nmi_refined")
if (coarse) {
  computed <- nrow(metrics)
  stopifnot(computed == length(slices) * length(seeds) * nrow(compute))
  metrics$source_run <- basename(dirname(run_dir))
  reused <- lapply(names(archived_runs), function(method) {
    path <- file.path(root, archived_runs[[method]], "full", "run_metrics.csv")
    stopifnot(identical(normalizePath(path), path))
    archive <- read.csv(path)
    archive <- archive[archive$method == method & archive$slice %in% slices &
                         archive$seed %in% seeds, setdiff(names(metrics), "source_run")]
    stopifnot(nrow(archive) == length(slices) * length(seeds),
              !anyDuplicated(archive[c("slice", "seed")]),
              all(abs(archive$neighbor_weight -
                        (grid$first[grid$method == method] + grid$second[grid$method == method]) / 100) < 1e-12))
    archive$source_run <- archived_runs[[method]]
    archive
  })
  metrics <- do.call(rbind, c(list(metrics), reused))
  methods <- grid$method
  weights <- (grid$first + grid$second) / 100
  metrics <- metrics[order(metrics$slice, metrics$seed, metrics$method), ]
  message("Computed ", computed, " runs and reused ", nrow(metrics) - computed, " runs")
}
stopifnot(nrow(metrics) == length(slices) * length(seeds) * length(weights),
          !anyDuplicated(metrics[c("slice", "seed", "method")]),
          all(is.finite(as.matrix(metrics[metric_names]))))
write.csv(metrics, "run_metrics.csv", row.names = FALSE)
write.csv(degrees, "first_ring_counts.csv", row.names = FALSE)
if (two_rings) {
  write.csv(unique(do.call(rbind, lapply(parts, `[[`, "second_degrees"))),
            "second_ring_counts.csv", row.names = FALSE)
}

slice_means <- aggregate(. ~ slice + method + neighbor_weight,
                         metrics[c("slice", "method", "neighbor_weight", metric_names)], mean)
group_means <- aggregate(. ~ method + neighbor_weight,
                         slice_means[setdiff(names(slice_means), "slice")], mean)
if (coarse) {
  group_means <- group_means[order(-group_means$ari_refined, -group_means$nmi_refined), ]
  arm <- grid[match(group_means$method, grid$method), ]
  group_means <- cbind(rank = seq_len(nrow(arm)), group_means,
                       arm[c("self", "first", "second", "source_run")])
  write.csv(grid, "arms.csv", row.names = FALSE)
}
if (feature_space) {
  group_means <- group_means[match(feature_arms$method, group_means$method), ]
  group_means <- cbind(group_means, feature_arms[c("self_view", "neighbor_view")])
  write.csv(feature_arms, "arms.csv", row.names = FALSE)
}
write.csv(slice_means, "slice_means.csv", row.names = FALSE)
write.csv(group_means, "group_means.csv", row.names = FALSE)
compare_to <- function(method, reference) {
  baseline <- slice_means[slice_means$method == reference, ]
  arm <- slice_means[slice_means$method == method, ]
  delta <- arm[metric_names] - baseline[match(arm$slice, baseline$slice), metric_names]
  cbind(arm[c("slice", "method", "neighbor_weight")], delta)
}
if (feature_space) {
  contrasts <- transform(compare_to("expression_expression", "neighbor_50"),
                         baseline = "neighbor_50")
} else if (coarse) {
  reference <- "two_rings_40_40_20"
  contrasts <- do.call(rbind, lapply(setdiff(methods, reference), compare_to, reference = reference))
  contrasts$baseline <- reference
} else {
  contrasts <- do.call(rbind, lapply(methods[-1L], compare_to, reference = "self_only"))
}
if (two_rings && !coarse) {
  contrasts$baseline <- "self_only"
  extra <- compare_to(ring_method, "neighbor_50")
  extra$baseline <- "neighbor_50"
  contrasts <- rbind(contrasts, extra)
}
write.csv(contrasts, "slice_contrasts.csv", row.names = FALSE)
contrast_groups <- if ("baseline" %in% names(contrasts)) {
  interaction(contrasts$method, contrasts$baseline)
} else {
  contrasts$method
}
summary <- do.call(rbind, lapply(split(contrasts, contrast_groups, drop = TRUE), function(x) {
  deltas <- x[metric_names]
  result <- data.frame(method = x$method[1L], neighbor_weight = x$neighbor_weight[1L],
                       metric = metric_names, mean_delta = vapply(deltas, mean, numeric(1)),
                       median_delta = vapply(deltas, median, numeric(1)),
                       slices_improved = colSums(deltas > 0), slices = nrow(x))
  if ("baseline" %in% names(x)) result$baseline <- x$baseline[1L]
  result
}))
write.csv(summary, "contrast_summary.csv", row.names = FALSE)

config <- data.frame(
  workers, seeds = paste(seeds, collapse = ","), slices = paste(slices, collapse = ","),
  neighbor_weights = paste(weights, collapse = ","), pca_num, anchor_quantile,
  anchor_layers = "automatic", anchor_feature = "unaveraged spot PCA",
  anchor_method = "BKHK_density", graph_distance = "cosine",
  objective = "anchor_degree", initialization = "spectral", optimizer = "coordinate_descent",
  st_nn_means = FALSE, SRIBG = FALSE, refine_label_num = refine_num,
  R = as.character(getRversion()), Seurat = as.character(packageVersion("Seurat")),
  aricode = as.character(packageVersion("aricode"))
)
if (feature_space) {
  config$expression_input <- "Seurat LogNormalize data, restricted to genes retained in PCA loadings"
  config$ring_weighting <- "uniform first Visium ring, excluding self; empty ring uses self"
} else if (coarse) {
  config$ring_weighting <- "cosine softmax within each ring, temperature 1; empty ring uses self"
  config$computed_runs <- computed
  config$reused_runs <- nrow(metrics) - computed
  config$seed_batches_per_slice <- length(seed_batches)
} else if (two_rings) {
  config$two_ring_graph_weights <- paste(ring_weights, collapse = ",")
  config$ring_weighting <- "cosine softmax within each ring, temperature 1; empty ring uses self"
  write.csv(data.frame(
    method = methods, self_weight = c(1, 0.5, ring_weights[["self"]]),
    first_ring_weight = c(0, 0.5, ring_weights[["first"]]),
    second_ring_weight = c(0, 0, ring_weights[["second"]]),
    ring_weighting = c("none", "uniform", "cosine softmax")
  ), "arms.csv", row.names = FALSE)
}
write.csv(config, "config.csv", row.names = FALSE)
message("PASS ", nrow(metrics), " runs")
