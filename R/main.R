#' Single-cell Clustering and Spatial Domain Identification via AnCHoR
#'
#' @param seu_obj A Seurat object.
#' @param data_type "sc" for single cell, "st" for spatial.
#' @param n.clusters expected number of cluster.
#' @param pca_num the number of PCA used to cluster.
#' @param anchor_feature select the feature used to select anchor, "Expr" for gene expression, "coord" for spatial coordinate, default is "Expr".
#' @param anchor_layers Number of BKHK layers, with 2^k anchors for k layers.
#'   By default, k is round(0.5 * log2(number of cells)). The effective number
#'   of layers is capped at 10 and keeps at least two cells per leaf.
#' @param anchor_knn neighbor anchor number in bipartite graph.
#' @param anchor_quantile neighbor anchor quantile in bipartite graph.
#' @param st_nn_means Apply the original spatial averaging before anchor selection.
#'   The neighborhood-expression graph mode uses unsmoothed spot PCA scores for
#'   anchor selection and the self-expression graph.
#' @param st_mean_num the number of adjacent spots included when calculating local mean expression
#' @param expr_bg_distance the distance method for construct bipartite graph from gene expression, it could be either "euclidean" or "pearson".
#' @param SRIBG In the original spatial workflow, whether to fuse the expression
#'   graph with the spatial-distance graph.
#' @param wbg Weight of the self-expression graph in the fusion. Defaults to
#'   0.5 in neighborhood-expression mode and 0.8 in spatial-distance mode.
#' @param seed random seed, default 123.
#' @param refine_label_num refine label for spatial
#' @param anchor_method Anchor selection method. The default, "BKHK_density",
#'   refines the BKHK anchors in expression feature space using 10 nearest
#'   neighbors and replaces at most 10% of the anchors, rounded down.
#'   Use "BKHK" for the original anchor selection.
#' @param objective Anchor label objective. The default, "anchor_degree",
#'   scales the graph Gram matrix by inverse square roots of anchor degrees
#'   during optimization. Use "original" for the original AnCHoR objective.
#'   Both modes decode cell memberships using the original graph.
#'   "anchor_degree_row" scales graph columns by anchor degree and then
#'   renormalizes each row, using that graph for optimization and decoding.
#' @param degree_alpha Anchor degree exponent between 0 and 1 for
#'   "anchor_degree_row". Defaults to 0.5.
#' @param optimizer Anchor label optimizer. The default, "coordinate_descent",
#'   runs coordinate descent once. "ils" starts from that solution and tries
#'   perturbing about 3% of the anchors before rerunning coordinate descent.
#'   "pairwise" starts from coordinate descent and searches for improving
#'   exchanges or joint moves among strongly linked anchor pairs.
#' @param ils_trials Number of perturbation trials for "ils". Defaults to 10.
#' @param initialization Anchor label initialization. The default, "spectral",
#'   clusters the row-normalized leading eigenvectors of the objective Gram
#'   matrix with K-means. It uses n.clusters up to the number of anchors.
#'   "random" uses the original random anchor labels.
#' @param spatial_graph Spatial graph mode. `"neighbor_expression"` averages the
#'   PCA scores of immediately adjacent spots and builds a second
#'   expression graph using the same anchors. `"coordinate"` uses the original
#'   spatial-distance graph and `"none"` uses one expression graph. With `NULL`,
#'   standard Visium objects, objects with a supplied grid, and square arrays
#'   use neighborhood-expression fusion by default.
#'   Explicit use of `st_nn_means`, `st_mean_num`, `SRIBG` or `wbg` with
#'   `spatial_graph = NULL` retains the original workflow and argument meanings.
#' @param spatial_grid Data frame of integer array positions with columns
#'   `array_row` and `array_col`. Identify spots with a `barcode` column or
#'   row names. Coordinates in Seurat metadata can be used in place of this
#'   argument. The Visium workflow can also obtain positions from the image.
#' @param spatial_lattice Array geometry. `"visium"` uses the original Visium
#'   six-neighbor ring. `"square"` uses the eight surrounding grid positions,
#'   including diagonals, and requires array positions but no Seurat image.
#'
#' @return A Seurat object
#' @import Seurat
#' @export
AnCHoR_cluster <- function(
  seu_obj,
  data_type = "sc",
  n.clusters,
  pca_num = 30,
  st_nn_means = TRUE,
  st_mean_num = 7,
  anchor_feature = "Expr",
  anchor_layers = NULL,
  anchor_knn = NULL,
  anchor_quantile = 0.1,
  expr_bg_distance = "cosine",
  SRIBG = TRUE,
  wbg = 0.8,
  seed = 123,
  refine_label_num = 30,
  anchor_method = c("BKHK_density", "BKHK"),
  objective = c("anchor_degree", "original", "anchor_degree_row"),
  degree_alpha = 0.5,
  optimizer = c("coordinate_descent", "ils", "pairwise"),
  ils_trials = 10L,
  initialization = c("spectral", "random"),
  spatial_graph = NULL,
  spatial_grid = NULL,
  spatial_lattice = c("visium", "square")
) {
  anchor_method <- match.arg(anchor_method)
  objective <- match.arg(objective)
  optimizer <- match.arg(optimizer)
  initialization <- match.arg(initialization)
  if (!is.numeric(n.clusters) || length(n.clusters) != 1L ||
      !is.finite(n.clusters) || n.clusters < 1 || n.clusters != floor(n.clusters)) {
    stop("n.clusters must be a positive integer")
  }
  effective_layers <- resolve_bkhk_layers(ncol(seu_obj), anchor_layers)
  if (!is.null(anchor_layers) && effective_layers < anchor_layers) {
    message("Reducing anchor_layers to ", effective_layers)
  }
  anchor_layers <- effective_layers

  watch <- stop_watch()
  watch$start()
  message("preprocess")

  n <- ncol(seu_obj) # cell number
  if (data_type == "st") {
    spatial_lattice <- match.arg(spatial_lattice)
    cells <- colnames(seu_obj)
    if (spatial_lattice == "square") {
      spatial_image <- NULL
      if (is.null(spatial_grid)) spatial_grid <- seu_obj[[]]
      coordinate <- spatial_grid_coordinates(spatial_grid, cells)
    } else {
      image_names <- Seurat::Images(seu_obj, assay = Seurat::DefaultAssay(seu_obj))
      if (!length(image_names)) image_names <- Seurat::Images(seu_obj)
      if (!length(image_names)) stop("Spatial clustering requires a Seurat image")
      spatial_image <- seu_obj[[image_names[1L]]]
      coordinate <- Seurat::GetTissueCoordinates(spatial_image)
      if (!all(cells %in% rownames(coordinate))) {
        stop("Spatial coordinates must cover all spots in the Seurat object")
      }
      coordinate <- as.matrix(coordinate[cells, 1:2, drop = FALSE])
    }
    if (is.null(spatial_graph)) {
      legacy <- !missing(st_nn_means) || !missing(st_mean_num) ||
        !missing(SRIBG) || !missing(wbg)
      spatial_graph <- if (!legacy &&
                           (inherits(spatial_image, c("VisiumV1", "VisiumV2")) ||
                            !is.null(spatial_grid))) {
        "neighbor_expression"
      } else if (SRIBG) {
        "coordinate"
      } else {
        "none"
      }
    } else {
      spatial_graph <- match.arg(spatial_graph, c("neighbor_expression", "coordinate", "none"))
    }
    SRIBG <- spatial_graph == "coordinate"
    if (spatial_graph == "neighbor_expression") {
      if (!missing(st_nn_means) && isTRUE(st_nn_means)) {
        stop("Set st_nn_means = FALSE with spatial_graph = 'neighbor_expression'")
      }
      st_nn_means <- FALSE
      if (missing(wbg)) wbg <- 0.5
      if (!is.numeric(wbg) || length(wbg) != 1L || !is.finite(wbg) || wbg < 0 || wbg > 1) {
        stop("wbg must be a number between 0 and 1 for neighborhood-expression fusion")
      }
    } else if (spatial_lattice == "visium" && !is.null(spatial_grid)) {
      stop("spatial_grid requires spatial_graph = 'neighbor_expression'")
    }
  }

  # reduce dim
  assay_name <- Seurat::DefaultAssay(seu_obj)

  if (!paste0("NormalizeData.", assay_name) %in% names(seu_obj@commands)) {
    seu_obj <- Seurat::NormalizeData(seu_obj, verbose = FALSE)
  }
  if (length(Seurat::VariableFeatures(seu_obj)) == 0) {
    seu_obj <- Seurat::FindVariableFeatures(seu_obj, verbose = FALSE)
  }
  if (!paste0("ScaleData.", assay_name) %in% names(seu_obj@commands)) {
    seu_obj <- Seurat::ScaleData(seu_obj, verbose = FALSE)
  }
  if (!"pca" %in% names(seu_obj@reductions)) {
    seu_obj <- Seurat::RunPCA(seu_obj, verbose = FALSE)
  }

  features_df <- Seurat::Embeddings(seu_obj, reduction = "pca")[, seq_len(pca_num), drop = FALSE]

  # spatial means-----
  if (data_type == "st" && st_nn_means == TRUE) {
    features_df <- spatial_nn_mean(
      cell_features = features_df,
      coord = coordinate,
      nnn = st_mean_num
      # radius = 139
    )
  }

  # select anchors-----
  message("select anchors")

  if (anchor_feature == "Expr") {
    anchor_feature_mat <- features_df
  } else if (anchor_feature == "coord") {
    anchor_feature_mat <- coordinate
  }

  anchor_results <- hKM(
    X = t(anchor_feature_mat),
    k = anchor_layers,
    seed = seed
  ) # BKHK
  anchors <- select_anchor(
    X = t(anchor_feature_mat),
    y = anchor_results$y,
    centres = anchor_results$centres
  )
  rm(anchor_feature_mat)

  if (anchor_method == "BKHK_density") {
    anchors <- replace_anchors_by_density(X = t(features_df), anchors = anchors)
  }

  sample_ids <- setdiff(seq_len(n), anchors)
  anchor_matrix <- t(features_df[anchors, , drop = FALSE])
  sample_matrix <- t(features_df[sample_ids, , drop = FALSE])

  # bgm: bipartite graph matrix-----
  message("bipartite graph")
  bgm <- construct_bipartite_graph(
    sample.matrix = sample_matrix,
    anchor.matrix = anchor_matrix,
    quantile_anchor = anchor_quantile,
    k = anchor_knn, # number of nearest neighbor
    method = expr_bg_distance
  )

  # Integrated bipartite graph-----
  # SRIBG: spatial_RNA_integrated_bipartite_graph
  if (data_type == "st" && spatial_graph == "neighbor_expression" && wbg < 1) {
    neighborhood <- spatial_neighbor_mean(
      features_df, spatial_image, seu_obj[[]], spatial_grid, lattice = spatial_lattice
    )
    neighbor_graph <- construct_bipartite_graph(
      sample.matrix = t(neighborhood[sample_ids, , drop = FALSE]),
      anchor.matrix = t(neighborhood[anchors, , drop = FALSE]),
      quantile_anchor = anchor_quantile,
      k = anchor_knn,
      method = expr_bg_distance
    )
    bgm <- wbg * bgm + (1 - wbg) * neighbor_graph
  } else if (data_type == "st" && SRIBG == TRUE) {
    sample_spatial_matrix <- t(coordinate[sample_ids, , drop = FALSE])
    anchor_spatial_matrix <- t(coordinate[anchors, , drop = FALSE])
    # bgm: spatial bipartite graph matrix
    sbgm <- construct_bipartite_graph(
      sample.matrix = sample_spatial_matrix,
      anchor.matrix = anchor_spatial_matrix,
      quantile_anchor = anchor_quantile,
      k = anchor_knn, # number of nearest neighbor
      method = "euclidean"
    )
    bgm <- (wbg * bgm + (1 - wbg) * sbgm) / 2 # wbg:
  }

  # label matrix-----
  message("optimize")
  set.seed(seed)
  label_matrix <- NULL
  n_initialized <- NULL
  if (initialization == "spectral") {
    n_initialized <- min(n.clusters, length(anchors))
    if (n_initialized < n.clusters) {
      message("Reducing spectral initialization to ", n_initialized,
              " clusters (one per anchor)")
    }
  } else {
    anchor_labels <- factor(sample.int(n.clusters, length(anchors), replace = TRUE))
    label_matrix <- if (nlevels(anchor_labels) == 1L) {
      matrix(1, nrow = length(anchors), ncol = 1L)
    } else {
      stats::model.matrix(~ anchor_labels - 1)
    }
  }
  RES <- anchor_optimize(bgm, label_matrix, objective = objective, degree_alpha = degree_alpha,
                        optimizer = optimizer, ils_trials = ils_trials,
                        initialization = if (initialization == "spectral") "spectral" else "provided",
                        n_clusters = n_initialized)

  # cluster results-----
  pred <- rep(NA, n)
  pred[sample_ids] <- RES$y
  pred[anchors] <- RES$label

  # refine label-----
  if (data_type == "st") {
    pred <- refine_label_knn(
      mat = coordinate,
      label = pred,
      nnn = refine_label_num
    )
  }

  seu_obj$AnCHoR_cluster <- factor(
    pred,
    levels = sort(unique(as.integer(pred))),
    ordered = TRUE
  )
  Idents(seu_obj) <- seu_obj$AnCHoR_cluster
  seu_obj$is_anchor <- FALSE
  seu_obj$is_anchor[anchors] <- TRUE

  elapsed <- watch$stop()
  message("elapsed: ", elapsed)
  RES$elapsed <- elapsed

  RES$parameters <- list(
    data_type = data_type,
    n.clusters = n.clusters,
    pca_num = pca_num,
    st_nn_means = st_nn_means,
    anchor_feature = anchor_feature,
    anchor_method = anchor_method,
    objective = objective,
    optimizer = optimizer,
    initialization = initialization,
    initialized_clusters = ncol(RES$U),
    ils_trials = if (optimizer == "ils") ils_trials else NULL,
    degree_alpha = if (objective == "anchor_degree_row") degree_alpha else NULL,
    anchor_layers = anchor_layers,
    anchor_knn = anchor_knn,
    anchor_quantile = anchor_quantile,
    expr_bg_distance = expr_bg_distance,
    SRIBG = SRIBG,
    wbg = wbg,
    spatial_graph = if (data_type == "st") spatial_graph else NULL,
    spatial_lattice = if (data_type == "st") spatial_lattice else NULL,
    seed = seed
  )

  seu_obj@tools[["AnCHoR"]] <- RES

  return(seu_obj)
}


#' Reference-based Label Transfer via AnCHoR
#'
#' @param seu_obj_1 Seurat object with AnCHoR results.
#' @param seu_obj_2 Another Seurat object of new data.
#' @param metaname The column used to predict from seu_obj_1.
#' @param query_is_normalized Whether the query assay already contains normalized
#'   expression in its data layer.
#' @param anchor_quantile Fraction of reference anchors considered for each
#'   query observation, ranked by cosine similarity. Must be in (0, 1] and
#'   defaults to 0.5. Nonpositive similarities are handled by the graph builder.
#'
#' @return A Seurat object
#' @export
AnCHoR_transfer <- function(
  seu_obj_1,
  seu_obj_2,
  metaname = "AnCHoR_cluster",
  query_is_normalized = FALSE,
  anchor_quantile = 0.5
) {
  if (!is.numeric(anchor_quantile) || length(anchor_quantile) != 1L ||
      !is.finite(anchor_quantile) || anchor_quantile <= 0 || anchor_quantile > 1) {
    stop("anchor_quantile must be a number greater than 0 and at most 1")
  }
  if (!metaname %in% colnames(seu_obj_1@meta.data)) {
    stop("metaname not in seu_obj_1@meta.data")
  }

  assay_name <- Seurat::DefaultAssay(seu_obj_1)

  if (!paste0("NormalizeData.", assay_name) %in% names(seu_obj_1@commands)) {
    seu_obj_1 <- Seurat::NormalizeData(seu_obj_1, verbose = FALSE)
  }
  if (length(Seurat::VariableFeatures(seu_obj_1)) == 0) {
    seu_obj_1 <- Seurat::FindVariableFeatures(seu_obj_1, verbose = FALSE)
  }
  if (!paste0("ScaleData.", assay_name) %in% names(seu_obj_1@commands)) {
    seu_obj_1 <- Seurat::ScaleData(seu_obj_1, verbose = FALSE)
  }
  if (!"pca" %in% names(seu_obj_1@reductions)) {
    seu_obj_1 <- Seurat::RunPCA(seu_obj_1, verbose = FALSE)
  }

  hvg <- Seurat::VariableFeatures(seu_obj_1)
  cell_labels <- seu_obj_1@meta.data[[metaname]]
  if ("AnCHoR" %in% names(seu_obj_1@tools)) {
    pca_num <- seu_obj_1@tools$AnCHoR$parameters$pca_num
    anchor_embedding <- Seurat::Embeddings(seu_obj_1, "pca")[
      seu_obj_1$is_anchor,
      1:pca_num
    ]
    anchor_label <- cell_labels[seu_obj_1$is_anchor]
  } else {
    pca_num <- 25
    cell_labels <- factor(cell_labels)
    ct_id_list <- lapply(levels(cell_labels), FUN = function(ct) {
      ct_id <- which(cell_labels == ct)
      if (length(ct_id) > 100) {
        ct_id <- sample(ct_id, size = 100, replace = FALSE)
      }
      return(ct_id)
    }) # cell type id
    ct_id <- unlist(ct_id_list)
    anchor_embedding <- Seurat::Embeddings(seu_obj_1, "pca")[
      ct_id,
      1:pca_num
    ]
    anchor_label <- cell_labels[ct_id]
  }

  hvg <- hvg[hvg %in% rownames(seu_obj_2)]
  pcaloading <- seu_obj_1@reductions$pca@feature.loadings[hvg, 1:pca_num]
  assay_name <- Seurat::DefaultAssay(seu_obj_2)
  if (!query_is_normalized &&
      !paste0("NormalizeData.", assay_name) %in% names(seu_obj_2@commands)) {
    seu_obj_2 <- Seurat::NormalizeData(seu_obj_2, verbose = FALSE)
  }
  seu_obj_2_temp <- seu_obj_2
  Seurat::VariableFeatures(seu_obj_2_temp) <- hvg
  seu_obj_2_temp <- Seurat::ScaleData(seu_obj_2_temp, verbose = FALSE)
  pca_embedding <- t(SeuratObject::LayerData(
    seu_obj_2_temp,
    layer = "scale.data"
  )[hvg, ]) %*%
    pcaloading
  rm(seu_obj_2_temp)

  bgm <- construct_bipartite_graph(
    sample.matrix = t(pca_embedding),
    anchor.matrix = t(anchor_embedding),
    quantile_anchor = anchor_quantile,
    method = "cosine"
  )

  label_matrix <- stats::model.matrix(~ anchor_label - 1)
  colnames(label_matrix) <- levels(anchor_label)
  FM <- bgm %*% label_matrix
  y <- apply(FM, 1, which.max)
  seu_obj_2$AnCHoR_transfer <- levels(anchor_label)[y]
  seu_obj_2$AnCHoR_transfer <- factor(
    seu_obj_2$AnCHoR_transfer,
    levels = levels(anchor_label),
    ordered = TRUE
  )
  SeuratObject::Idents(seu_obj_2) <- seu_obj_2$AnCHoR_transfer
  seu_obj_2@tools[["AnCHoR_membership"]] <- FM

  return(seu_obj_2)
}
