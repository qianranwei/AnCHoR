spatial_grid_coordinates <- function(grid, cells) {
  columns <- c("array_row", "array_col")
  if (!is.data.frame(grid) || !all(columns %in% names(grid))) {
    stop("spatial_grid must have array_row and array_col columns")
  }
  barcodes <- if ("barcode" %in% names(grid)) grid$barcode else rownames(grid)
  if (anyNA(barcodes) || anyDuplicated(barcodes) || !all(cells %in% barcodes)) {
    stop("spatial_grid must uniquely identify all spots by barcode")
  }
  xy <- as.matrix(grid[match(cells, barcodes), columns, drop = FALSE])
  if (!is.numeric(xy) || any(!is.finite(xy)) || any(xy != round(xy)) ||
      anyDuplicated(as.data.frame(xy))) {
    stop("Spatial array coordinates must be finite, unique integer pairs")
  }
  rownames(xy) <- cells
  xy
}

spatial_neighbor_mean <- function(features, image, metadata, grid, lattice = "visium") {
  cells <- rownames(features)
  n <- nrow(features)
  columns <- c("array_row", "array_col")
  if (is.null(grid) && all(columns %in% names(metadata))) {
    grid <- metadata[columns]
  }
  if (is.null(grid) && lattice == "visium" && inherits(image, "VisiumV1")) {
    positions <- Seurat::GetTissueCoordinates(image, scale = NULL, cols = NULL)
    if (all(c("row", "col") %in% names(positions))) {
      grid <- stats::setNames(positions[c("row", "col")], columns)
    }
  }

  if (!is.null(grid) || lattice == "square") {
    xy <- spatial_grid_coordinates(grid, cells)
    if (lattice == "square") {
      offsets <- rbind(c(-1, -1), c(-1, 0), c(-1, 1), c(0, -1),
                       c(0, 1), c(1, -1), c(1, 0), c(1, 1))
    } else {
      offsets <- rbind(c(0, -2), c(0, 2), c(-1, -1), c(-1, 1), c(1, -1), c(1, 1))
    }
    keys <- paste(xy[, 1L], xy[, 2L])
    neighbors <- vapply(seq_len(nrow(offsets)), function(i) {
      match(paste(xy[, 1L] + offsets[i, 1L], xy[, 2L] + offsets[i, 2L]), keys)
    }, integer(n))
    dim(neighbors) <- c(n, nrow(offsets))
  } else {
    if (!inherits(image, c("VisiumV1", "VisiumV2"))) {
      stop("Neighborhood-expression fusion requires Visium array positions or a standard Visium image")
    }
    positions <- Seurat::GetTissueCoordinates(image, scale = NULL)
    xy <- as.matrix(positions[cells, 1:2, drop = FALSE])
    diameter <- Seurat::ScaleFactors(image)$spot
    if (length(diameter) != 1L || !is.finite(diameter) || diameter <= 0 ||
        any(!is.finite(xy)) || anyDuplicated(as.data.frame(xy))) {
      stop("Visium pixel coordinates or spot scale are unavailable; supply spatial_grid")
    }
    # Standard Visium spots are 55 µm across with a 100 µm pitch. The
    # radius lies between the first shell and the second shell (sqrt(3) pitches).
    pitch <- diameter * (100 / 55)
    neighbors <- RANN::nn2(xy, k = min(n, 8L), searchtype = "radius",
                          radius = 1.35 * pitch)$nn.idx
    neighbors[neighbors == 0L | neighbors == row(neighbors)] <- NA_integer_
    if (any(rowSums(!is.na(neighbors)) > 6L)) {
      stop("Image positions do not match a standard Visium first ring; supply spatial_grid")
    }
  }

  links <- which(!is.na(neighbors), arr.ind = TRUE)
  centers <- links[, 1L]
  degree <- tabulate(centers, nbins = n)
  isolated <- which(degree == 0L)
  mean_matrix <- Matrix::sparseMatrix(
    i = c(centers, isolated),
    j = c(neighbors[links], isolated),
    x = c(1 / degree[centers], rep(1, length(isolated))),
    dims = c(n, n)
  )
  as.matrix(mean_matrix %*% features)
}
