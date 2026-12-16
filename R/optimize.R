construct_bipartite_graph <- function(
  sample.matrix,
  anchor.matrix,
  quantile_anchor = NULL,
  k = NULL,
  method = "euclidean"
) {
  # row feature
  # column sample
  n <- ncol(sample.matrix)
  m <- ncol(anchor.matrix)

  type <- switch(
    method,
    euclidean = "distance",
    pearson = "similarity",
    spearman = "similarity",
    cosine = "similarity"
  )

  # mat: n行m列
  if (method == "euclidean") {
    # sed: square of Euclidean distance
    mat <- apply(
      anchor.matrix,
      MARGIN = 2,
      FUN = function(x) {
        (sample.matrix - x)^2 |> colSums()
      }
    )
  } else if (method == "pearson") {
    mat <- stats::cor(x = sample.matrix, y = anchor.matrix, method = "pearson")
  } else if (method == "spearman") {
    mat <- stats::cor(x = sample.matrix, y = anchor.matrix, method = "spearman")
  } else if (method == "cosine") {
    mat <- calc_cosine(A = t(sample.matrix), B = t(anchor.matrix))
  }

  if (type == "distance") {
    if (!is.null(quantile_anchor)) {
      # 取下10%分位数作为临界
      d_w_kp1 <- apply(mat, MARGIN = 1, FUN = function(x) {
        threshold <- stats::quantile(x, probs = quantile_anchor)
        d <- x[x > threshold] |> min() # 大于临界的最小值
        return(d)
      })
    } else if (!is.null(k)) {
      if (k > m) {
        stop("k must be samller than m")
      }
      # x_i与W_{k+1}的距离，每行从小到大排序，取第k+1个值
      d_w_kp1 <- apply(mat, MARGIN = 1, FUN = function(x) sort(x)[k + 1])
    }

    # d(x_i,w_{k+1})
    # 距离排序前k的，都赋值为第K+1远的距离
    # 从第k+1远的样本开始，往后的距离都赋值为0
    d_w_kp1_m <- matrix(d_w_kp1, nrow = n, ncol = m)
    d_w_kp1_m[mat >= d_w_kp1] <- 0

    # sum(d(x_i,w_h)) h=1,2,...,k
    # 距离排序前k的，保持不变
    # 从第k+1远的样本开始，往后的距离都赋值为0
    d_w_1_K <- mat
    d_w_1_K[mat >= d_w_kp1] <- 0

    # sum_d_w_1_K <- rowSums(d_w_1_K)
    # bgm <- (d_w_kp1_m - d_w_1_K)/(k*d_w_kp1 - sum_d_w_1_K)

    mat <- d_w_kp1_m - d_w_1_K
    bgm <- mat / rowSums(mat)
  } else {
    # x_i与W_{k+1}的距离，每行从大到小排序，取第k个值
    # d_w_kp1 <- apply(mat, MARGIN = 1, FUN = function(x) sort(x)[k])

    # 取上10%分位数
    threshold <- apply(mat, MARGIN = 1, FUN = function(x) {
      stats::quantile(x, probs = 1 - quantile_anchor)
    })
    if (!all(threshold > 0)) {
      threshold[threshold < 0] <- 0
    } # 如果存在负相关，删除负相关的部分

    # A spot with no positive similarity still needs an anchor to be decoded.
    # Share its weight across the anchors with the largest signed similarity.
    no_positive <- which(rowSums(mat > 0) == 0L)
    strongest <- mat[no_positive, , drop = FALSE]
    mat[mat < threshold] <- 0
    if (length(no_positive)) {
      mat[no_positive, ] <- strongest == matrixStats::rowMaxs(strongest)
    }
    bgm <- mat / rowSums(mat)
  }

  return(bgm) # bgm: Bipartite Graph Matrix
}

anchor_optimize <- function(B, U0,
                            objective = c("original", "anchor_degree", "anchor_degree_row"),
                            degree_alpha = 0.5,
                            optimizer = c("coordinate_descent", "ils", "pairwise"),
                            ils_trials = 10L,
                            initialization = c("provided", "spectral"),
                            n_clusters = ncol(U0)) {
  # Input
  # B   anchor graph n*m
  # U0  is the initial label matrix m*c, or NULL with an explicit spectral cluster count.

  # Output
  # y     is the label vector of n samples n*1
  # label is the label vector of m anchors m*1
  # U     is the label matrix of m anchors m*c
  # iter  is the number of iterations
  # obj   is the objective function value
  # The code is translated by GPT-4

  objective <- match.arg(objective)
  optimizer <- match.arg(optimizer)
  initialization <- match.arg(initialization)
  normalize_degree <- objective != "original"
  if (normalize_degree) {
    degree <- colSums(B)
    if (any(!is.finite(degree) | degree < 0)) {
      stop("Anchor degrees must be finite and nonnegative")
    }
  }
  if (objective == "anchor_degree_row") {
    if (!is.numeric(degree_alpha) || length(degree_alpha) != 1L ||
        !is.finite(degree_alpha) || degree_alpha < 0 || degree_alpha > 1) {
      stop("degree_alpha must be a number between 0 and 1")
    }
    B <- sweep(B, 2L, (degree + 1e-8)^degree_alpha, "/")
    row_total <- rowSums(B)
    if (any(!is.finite(row_total) | row_total <= 0)) {
      stop("Anchor degree and row normalization requires a positive weight sum for every cell")
    }
    B <- B / row_total
  }
  BBB <- 2 * (t(B) %*% B)
  if (objective == "anchor_degree") {
    # Scale the Gram matrix on both sides without making a second dense graph.
    degree_scale <- sqrt(degree + 1e-8)
    BBB <- sweep(sweep(BBB, 1L, degree_scale, "/"), 2L, degree_scale, "/")
  }
  XX <- diag(BBB) / 2
  if (initialization == "spectral") {
    U0 <- anchor_spectral_labels(BBB / 2, n_clusters)
  }
  clamp_squared_norm <- normalize_degree || optimizer != "coordinate_descent"
  fit <- anchor_coordinate_descent(BBB, XX, U0, clamp_squared_norm)
  if (optimizer == "ils") {
    fit <- anchor_iterated_local_search(BBB, XX, fit, ils_trials)
  }
  if (optimizer == "pairwise") {
    fit <- anchor_pairwise_search(BBB, XX, fit)
  }

  FM <- B %*% fit$U # Decode with the row-normalized graph only in anchor_degree_row mode.
  result <- list(y = apply(FM, 1, which.max), label = fit$label, U = fit$U,
                 iter = fit$iter, obj = fit$obj, FM = FM, p = matrixStats::rowMaxs(FM))
  if (optimizer == "ils") {
    result$ils <- fit$ils
  }
  if (optimizer == "pairwise") {
    result$pairwise <- fit$pairwise
  }
  result
}

anchor_spectral_labels <- function(S, classes) {
  m <- nrow(S)
  if (classes == 1L) return(matrix(1, nrow = m, ncol = 1L))
  if (classes == m) return(diag(m))

  vectors <- NULL
  if (requireNamespace("RSpectra", quietly = TRUE)) {
    vectors <- tryCatch(
      RSpectra::eigs_sym(S, k = classes, which = "LA",
                         opts = list(initvec = stats::rnorm(m)))$vectors,
      error = function(e) NULL
    )
  }
  if (is.null(vectors) || ncol(vectors) != classes) {
    vectors <- eigen(S, symmetric = TRUE)$vectors[, seq_len(classes), drop = FALSE]
  }
  embedding <- vectors / pmax(sqrt(rowSums(vectors^2)), 1e-10)
  centers <- min(classes, sum(!duplicated(embedding, MARGIN = 1L)))
  labels <- if (centers == 1L) {
    rep(1L, m)
  } else {
    stats::kmeans(embedding, centers = centers, nstart = 10L, iter.max = 100L)$cluster
  }
  if (centers < classes) {
    # A repeated embedding can seed an extra class without emptying its group.
    extra <- seq.int(centers + 1L, classes)
    labels[which(duplicated(labels))[seq_along(extra)]] <- extra
  }
  U <- matrix(0, nrow = m, ncol = classes)
  U[cbind(seq_len(m), labels)] <- 1
  U
}

anchor_coordinate_descent <- function(BBB, XX, U, clamp_squared_norm) {
  m <- nrow(U)
  aa <- colSums(U)
  label <- apply(U, 1, which.max)
  BBUU <- BBB %*% U # BBUU(i, :) bh'Bul
  ybby <- diag(t(U) %*% BBUU / 2)

  # compute Initial objective function value
  obj <- sum(ybby^(1 / 2))

  for (iter in 1:30) {
    for (i in 1:m) {
      mm <- label[i]
      if (aa[mm] == 1) {
        next
      }

      V2 <- ybby + (BBUU[i, ] + XX[i]) * (1 - U[i, ])
      V1 <- ybby - (BBUU[i, ] - XX[i]) * U[i, ]
      if (clamp_squared_norm) {
        # These are squared norms. Avoid negative values from cancellation.
        V2 <- pmax(V2, 0)
        V1 <- pmax(V1, 0)
      }
      delta <- sqrt(V2) - sqrt(V1)
      q <- which.max(delta)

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

    # compute objective function value
    obj <- c(obj, sum(ybby^(1 / 2)))
    if (iter > 1 && abs(obj[iter + 1] - obj[iter]) < 10^-6) {
      break
    }
  }

  list(label = label, U = U, iter = iter, obj = obj)
}

anchor_iterated_local_search <- function(BBB, XX, best, trials) {
  if (!is.numeric(trials) || length(trials) != 1L || !is.finite(trials) ||
      trials < 0 || trials != floor(trials)) {
    stop("ils_trials must be a nonnegative integer")
  }
  objective_value <- function(U) sum(sqrt(pmax(colSums(U * (BBB %*% U)) / 2, 0)))
  best_value <- objective_value(best$U)
  best_trace <- best_value
  accepted <- 0L
  total_iterations <- best$iter
  m <- nrow(best$U)
  classes <- ncol(best$U)
  perturbations <- max(1L, ceiling(0.03 * m))

  if (classes > 1L && classes < m) {
    for (trial in seq_len(trials)) {
      perturbed <- best$U
      counts <- colSums(perturbed)
      movable <- which(counts[best$label] > 1L)
      chosen <- movable[sample.int(length(movable), min(perturbations, length(movable)))]
      for (i in chosen) {
        from <- best$label[i]
        if (counts[from] == 1L) next
        to <- sample.int(classes - 1L, 1L)
        to <- to + (to >= from)
        perturbed[i, from] <- 0
        perturbed[i, to] <- 1
        counts[from] <- counts[from] - 1L
        counts[to] <- counts[to] + 1L
      }

      candidate <- anchor_coordinate_descent(BBB, XX, perturbed, clamp_squared_norm = TRUE)
      total_iterations <- total_iterations + candidate$iter
      value <- objective_value(candidate$U)
      if (value > best_value + 1e-10) {
        best <- candidate
        best_value <- value
        accepted <- accepted + 1L
      }
      best_trace <- c(best_trace, best_value)
    }
  }

  best$ils <- list(best_objective = best_trace, accepted = accepted,
                   total_iterations = total_iterations)
  best
}
