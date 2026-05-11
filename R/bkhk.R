# calculate distance between sample and center
#
# @param a matrix with row feature and column sample
# @param b matrix with row feature and column center
#
# @return one-hot matrix with 2 column
L2_distance_1 <- function(a, b) {
  if (nrow(a) == 1) {
    # If input data a or b is a single row (1 x n),
    # extend it to a 2 x n matrix by padding with a row of zeros.
    a <- rbind(a, matrix(data = 0, nrow = 1, ncol = ncol(a)))
    b <- rbind(b, matrix(data = 0, nrow = 1, ncol = ncol(b)))
  }

  aa <- colSums(a * a) # Sum of squares for each sample (squared distance to origin)
  bb <- colSums(b * b) # Sum of squares for each column in b (1 x m vector)
  ab <- t(a) %*% b # Dot product of a and b (n x m matrix)

  n <- length(aa) # Number of samples in a
  m <- length(bb) # Number of samples in b

  # Calculate the squared Euclidean distance using the expansion: (a-b)^2 = a^2 + b^2 - 2ab
  d <- matrix(data = rep(aa, m), ncol = m) +
    matrix(data = rep(bb, n), nrow = n, byrow = TRUE) -
    2 * ab
  return(d)
}

BalancedKM_with_one_XX <- function(X, ratio = 0.5, InitF = NULL, seed = NULL) {
  class_num <- 2 # Number of clusters/classes
  n <- ncol(X) # Number of samples (observations)

  if (is.null(InitF)) {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    repeat {
      # Randomly assign initial labels
      StartInd <- sample(x = 1:class_num, size = n, replace = TRUE) |>
        as.factor()

      # Ensure at least two classes are present to prevent errors in the next step
      if (length(levels(StartInd)) != 1) break
    }
    # Convert label vector to a one-hot label matrix
    InitF <- stats::model.matrix(~ StartInd - 1)
  }
  if (ratio > 0.5) {
    stop("ratio should not larger than 0.5")
  }
  # if(ratio < 0) ratio <- 0

  a <- floor(n * ratio) # Target size for the first cluster
  b <- n - a # Target size for the second cluster

  ohm <- InitF # One-hot matrix
  last <- InitF[, 1]

  for (i in 1:100) {
    # Compute cluster centers: rows represent dimensions, columns represent clusters
    centre <- X %*% ohm %*% solve(t(ohm) %*% ohm)

    # Calculate L2 distance between each sample and the two cluster centers
    Q <- L2_distance_1(a = X, b = centre)

    # Calculate the difference: distance to Cluster 1 minus distance to Cluster 2
    # Smaller values indicate a higher affinity for Cluster 1
    q <- Q[, 1] - Q[, 2]

    # Get indices sorted by the distance difference (ascending)
    idx <- order(q)

    # Update label matrix F
    ohm[, 1] <- 0
    # Assign the 'a' samples with the smallest relative distance to Cluster 1
    ohm[idx[1:a], 1] <- 1
    ohm[, 2] <- 1 - ohm[, 1]

    # Stop the loop if labels have converged (no change since last iteration)
    if (all(ohm[, 1] == last)) {
      break
    }
    last <- ohm[, 1]
  }

  # Convert the one-hot matrix back to a label vector
  y <- ohm[, 1]
  y[y == 0] <- 2

  return(list(centre = centre, ohm = ohm, y = y))
}


hKM <- function(X, k, seed = NULL) {
  # X must be a standard matrix; sparse matrix classes are not supported
  # k represents the number of hierarchical layers
  d <- nrow(X) # Number of dimensions (features)
  n <- ncol(X) # Number of samples (observations)
  y <- rep(1, n) # Initialize all samples with a single starting label
  for (i in 1:k) {
    centres <- matrix(nrow = d, ncol = 2^i)
    y2 <- rep(0, n)
    for (j in sort(unique(y))) {
      id <- which(y == j)
      Xsub <- X[, id]
      results <- BalancedKM_with_one_XX(X = Xsub, seed = seed)
      y2[id] <- results$y + 2 * (j - 1)
      centres[, (2 * j - 1):(2 * j)] <- results$centre
    }
    y <- y2
  }
  return(list(y = y, centres = centres))
}

select_anchor <- function(X, y, centres) {
  clusters <- unique(y)
  anchors <- rep(x = 0, length(clusters))
  for (i in sort(clusters)) {
    id <- which(y == i)
    Xsub <- X[, id]
    d <- colSums((Xsub - centres[, i])^2)
    anchors[i] <- id[which.min(d)]
  }
  return(anchors)
}
