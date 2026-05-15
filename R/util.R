stop_watch = function() {
  # create a stop watch function

  start_time = stop_time = NULL
  start = function() start_time <<- Sys.time()
  stop = function() {
    stop_time <<- Sys.time()
    difftime(stop_time, start_time, units = "secs") |> as.numeric()
  }
  list(start = start, stop = stop)
}

spatial_nn_mean <- function(cell_features, coord, radius = NULL, nnn = 6) {
  # spatial nearst neighber mean
  # feature: row sample，column feature
  # coord row sample，column feature
  # nnn: nearest neighbor number
  num <- nrow(coord)
  spatial_dist <- stats::dist(coord) |> as.matrix()

  if (!is.null(radius)) {
    nnid_list <- apply(spatial_dist < radius, MARGIN = 1, which)
    nnid <- unlist(nnid_list, use.names = FALSE)
    nn_num <- sapply(nnid_list, length) # number of nearest spot
  } else if (!is.null(nnn)) {
    nn_order <- apply(spatial_dist, MARGIN = 1, order)
    nnid <- nn_order[1:7, ] |> as.integer()
    nn_num <- rep(7, num)
  }
  group_vec <- rep(1:num, nn_num)
  mean_features <-
    (Matrix::sparseMatrix(
      i = group_vec,
      j = seq_along(group_vec),
      x = 1,
      dims = c(num, length(group_vec))
    ) %*%
      cell_features[nnid, ]) /
    nn_num
  mean_features <- as.matrix(mean_features)

  return(mean_features)
}

refine_label_knn <- function(mat, label, nnn = 50) {
  dist_mat <- stats::dist(mat) |> as.matrix() # Calculate the distance matrix between samples, defaulting to Euclidean distance.
  labels <- apply(dist_mat, MARGIN = 1, function(x) {
    neigh_label <- label[order(x)[1:nnn]] # Get the labels of the radius nearest samples
    table(neigh_label) |> which.max() |> names() # Set the most frequent label as the new label for the sample.
  })
  return(labels)
}

calc_cosine <- function(A, B) {
  dot_prod <- A %*% t(B)
  B_magnitude <- rowSums(B^2) |> sqrt()
  A_magnitude <- rowSums(A^2) |> sqrt()
  AB_magnitude_prod <- as.matrix(A_magnitude) %*% t(B_magnitude)
  cosine_distance <- dot_prod / AB_magnitude_prod
  return(cosine_distance)
}


#' Generate Simulated scRNA-seq or Spatial Transcriptomics Data (Seurat V4 Native)
#'
#' @description
#' This function simulates either single-cell RNA sequencing (scRNA-seq) or Spatial
#' Resolved Transcriptomics (SRT) count matrices utilizing the Negative Binomial distribution.
#' It introduces differentially expressed genes (DEGs) to mimic biological heterogeneity.
#' If the spatial mode is selected (\code{type = "st"}), it automatically generates tissue
#' coordinates using an even grid layout (simulating spatial arrays like Visium). Spatial
#' domains are generated using nearest-neighbor assignment to ensure continuous tissue patches.
#'
#' @param n_cells Integer. The total number of cells/spots to simulate. Default is 3000.
#' @param n_genes Integer. The total number of genes to simulate. Default is 20000.
#' @param n_clusters Integer. The number of cell subpopulations or spatial domains to simulate. Default is 3.
#' @param type Character. The type of data to generate: \code{"sc"} for single-cell RNA-seq,
#' or \code{"st"} for spatial transcriptomics. Default is \code{"sc"}.
#' @param seed_params Integer. Random seed for generating underlying cluster parameters
#' (mean, dispersion, and DEGs). Default is 42.
#' @param seed_counts Integer. Random seed for cell cluster assignment, spatial coordinate
#' generation, and NB count sampling. Default is 123.
#'
#' @return A \code{Seurat} object (V4 structure).
#' \itemize{
#'   \item The sparse count matrix is stored in the RNA assay.
#'   \item The true labels are stored in \code{meta.data$True_Cluster}.
#'   \item If \code{type = "st"}, spatial coordinates are natively stored within a \code{SlideSeq}
#'   object in the \code{@images$slice1} slot, arranged in an even grid.
#' }
#'
#' @export
#'
#' @examples
#' \donttest{
#' # Generate scRNA-seq Data (Default)
#' sc_obj <- generate_sim_data(n_cells = 500, n_genes = 1000)
#'
#' # Generate ST data (Automatically uses Grid Layout)
#' st_grid <- generate_sim_data(n_cells = 900, n_genes = 1000, type = "st")
#'
#' # Visualize the evenly distributed spatial domains
#' # Seurat::SpatialDimPlot(st_grid, group.by = "True_Cluster", pt.size.factor = 2)
#' }
generate_sim_data <- function(
  n_cells = 500,
  n_genes = 1000,
  n_clusters = 3,
  type = c("sc", "st"),
  seed_params = 42,
  seed_counts = 123
) {
  type <- match.arg(type)

  # ==========================================
  # Step 1: Generating Underlying Biological Distribution Parameters
  # ==========================================
  set.seed(seed_params)

  base_size <- stats::runif(n_genes, min = 0.1, max = 5)
  base_mu <- stats::rlnorm(n_genes, meanlog = -1, sdlog = 1.5)
  cluster_mu <- matrix(
    rep(base_mu, n_clusters),
    nrow = n_genes,
    ncol = n_clusters
  )

  de_prob <- 0.05
  for (k in 1:n_clusters) {
    is_de <- stats::runif(n_genes) < de_prob
    fold_change <- stats::rlnorm(sum(is_de), meanlog = log(4), sdlog = 0.5)
    direction <- sample(c(1, -1), sum(is_de), replace = TRUE)
    fold_change <- ifelse(direction == 1, fold_change, 1 / fold_change)
    cluster_mu[is_de, k] <- cluster_mu[is_de, k] * fold_change
  }

  # ==========================================
  # Step 2: Assigning Cell Coordinates, Categories, and Generating Expression Levels
  # ==========================================
  set.seed(seed_counts)

  x_coords <- numeric(n_cells)
  y_coords <- numeric(n_cells)
  cell_labels <- integer(n_cells)

  if (type == "st") {
    # Grid Layout and Voronoi Spatial Domain Assignment
    grid_dim <- ceiling(sqrt(n_cells))
    grid_points <- expand.grid(x = 1:grid_dim, y = 1:grid_dim)

    grid_points <- grid_points[1:n_cells, ]
    x_coords <- grid_points$x
    y_coords <- grid_points$y

    center_indices <- sample(1:n_cells, n_clusters)
    centers_x <- x_coords[center_indices]
    centers_y <- y_coords[center_indices]

    for (i in 1:n_cells) {
      dists <- sqrt((x_coords[i] - centers_x)^2 + (y_coords[i] - centers_y)^2)
      cell_labels[i] <- which.min(dists)
    }
  } else {
    # Randomly Assigning Single-Cell Categories
    cell_labels <- sample(1:n_clusters, n_cells, replace = TRUE)
  }

  i_idx <- integer()
  j_idx <- integer()
  x_val <- numeric()

  for (j in 1:n_cells) {
    current_cluster <- cell_labels[j]
    cell_mu <- cluster_mu[, current_cluster]

    counts <- stats::rnbinom(n = n_genes, size = base_size, mu = cell_mu)
    nonzero_idx <- which(counts > 0)

    if (length(nonzero_idx) > 0) {
      i_idx <- c(i_idx, nonzero_idx)
      j_idx <- c(j_idx, rep(j, length(nonzero_idx)))
      x_val <- c(x_val, counts[nonzero_idx])
    }
  }

  sim_matrix <- Matrix::sparseMatrix(
    i = i_idx,
    j = j_idx,
    x = x_val,
    dims = c(n_genes, n_cells),
    dimnames = list(paste0("Gene", 1:n_genes), paste0("Spot", 1:n_cells))
  )

  # ==========================================
  # Step 3: Constructing the Seurat Object
  # ==========================================
  cell_metadata <- data.frame(
    True_Cluster = paste0("Class_", cell_labels),
    row.names = colnames(sim_matrix)
  )

  project_name <- ifelse(type == "st", "Simulated_SRT", "Simulated_scRNA")
  seurat_obj <- Seurat::CreateSeuratObject(
    counts = sim_matrix,
    meta.data = cell_metadata,
    project = project_name
  )
  Seurat::Idents(seurat_obj) <- cell_metadata$True_Cluster

  if (type == "st") {
    coords_df <- data.frame(
      imagerow = y_coords,
      imagecol = x_coords,
      row.names = colnames(sim_matrix)
    )

    spatial_obj <- methods::new(
      "SlideSeq",
      assay = "RNA",
      key = "image_",
      coordinates = coords_df
    )
    seurat_obj[["slice1"]] <- spatial_obj
  }

  return(seurat_obj)
}
