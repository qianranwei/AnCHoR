#' Single-cell Clustering and Spatial Domain Identification via AnCHoR
#'
#' @param seu_obj A Seurat object.
#' @param data_type "sc" for single cell, "st" for spatial.
#' @param n.clusters expected number of cluster.
#' @param pca_num the number of PCA used to cluster.
#' @param anchor_feature select the feature used to select anchor, "Expr" for gene expression, "coord" for spatial coordinate, default is "Expr".
#' @param anchor_layers setting n layers will get 2^n anchors.
#' @param anchor_knn neighbor anchor number in bipartite graph.
#' @param anchor_quantile neighbor anchor quantile in bipartite graph.
#' @param st_nn_means spatial nearest neighber means.
#' @param st_mean_num the number of adjacent spots included when calculating local mean expression
#' @param expr_bg_distance the distance method for construct bipartite graph from gene expression, it could be either "euclidean" or "pearson".
#' @param SRIBG logical, TRUE for integrating spatial bipartite graph, FALSE for not.
#' @param wbg weight of gene expression in weight bipartite_graph.
#' @param seed random seed, default 123.
#' @param refine_label_num refine label for spatial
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
  anchor_layers = 10,
  anchor_knn = NULL,
  anchor_quantile = 0.1,
  expr_bg_distance = "cosine",
  SRIBG = TRUE,
  wbg = 0.8,
  seed = 123,
  refine_label_num = 30
) {
  if (2^(anchor_layers + 1) > ncol(seu_obj)) {
    anchor_layers <- log2(ncol(seu_obj)) |> floor() - 1
    message(
      "anchor number is bigger than half of cell number, reduce anchor_layers to ",
      anchor_layers
    )
  }

  watch <- stop_watch()
  watch$start()
  message("preprocess")

  n <- ncol(seu_obj) # cell number
  if (data_type == "st") {
    coordinate <- Seurat::GetTissueCoordinates(seu_obj)[, 1:2] |> as.matrix()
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

  features_df <- Seurat::Embeddings(seu_obj, reduction = "pca")[, 1:pca_num]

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

  anchor_matrix <- features_df[anchors, ] |> t()
  sample_matrix <- features_df[setdiff(1:n, anchors), ] |> t()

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
  if (data_type == "st" && SRIBG == TRUE) {
    sample_spatial_matrix <- coordinate[setdiff(1:n, anchors), ] |> t()
    anchor_spatial_matrix <- coordinate[anchors, ] |> t()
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
  message("optimze")
  # Randomly initialize the labels of anchors.
  set.seed(seed)
  anchor_labels <- sample(
    x = 1:n.clusters,
    size = length(anchors),
    replace = TRUE
  ) |>
    factor()
  label_matrix <- stats::model.matrix(~ anchor_labels - 1)
  RES <- anchor_optimize(bgm, label_matrix)

  # cluster results-----
  pred <- rep(NA, n)
  pred[setdiff(1:n, anchors)] <- RES$y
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
    levels = paste0(1:length(unique(pred))),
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
    anchor_layers = anchor_layers,
    anchor_knn = anchor_knn,
    anchor_quantile = anchor_quantile,
    expr_bg_distance = expr_bg_distance,
    SRIBG = SRIBG,
    wbg = wbg,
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
#'
#' @return A Seurat object
#' @export
AnCHoR_transfer <- function(seu_obj_1, seu_obj_2, metaname = "AnCHoR_cluster") {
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
  if (!paste0("NormalizeData.", assay_name) %in% names(seu_obj_2@commands)) {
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
    quantile_anchor = 0.1,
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
  Idents(seu_obj_2) <- seu_obj_2$AnCHoR_transfer
  seu_obj_2@tools[["AnCHoR_membership"]] <- FM

  return(seu_obj_2)
}
