# select anchor
dpc_anchor <- function(X) {
  feature_dist <- dist(X)
  feature_clust <- densityClust::densityClust(feature_dist, gaussian = TRUE)
  feature_clust$delta * feature_clust$rho
  # anchors <- which(
  #   (feature_clust$delta > quantile(feature_clust$delta,0.8)) &
  #     (feature_clust$rho > quantile(feature_clust$rho,0.2))
  # )
}

# bipartite
construct_bipartite_graph <- function(
  sample.matrix,
  anchor.matrix,
  quantile_anchor = NULL,
  k = NULL,
  method = "euclidean"
) {
  # 行是特征
  # 列是样本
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
    mat <- cor(x = sample.matrix, y = anchor.matrix, method = "pearson")
  }

  if (type == "distance") {
    if (!is.null(quantile_anchor)) {
      # 取下10%分位数作为临界
      d_w_kp1 <- apply(mat, MARGIN = 1, FUN = function(x) {
        threshold <- quantile(x, probs = quantile_anchor)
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
      quantile(x, probs = 1 - quantile_anchor)
    })
    if (!all(threshold > 0)) {
      threshold[threshold < 0] <- 0
    } # 如果存在负相关，删除负相关的部分

    mat[mat < threshold] <- 0
    bgm <- mat / rowSums(mat)
  }

  return(bgm) # bgm: Bipartite Graph Matrix
}

FCAG <- function(B, U0) {
  # Input
  # B   anchor graph n*m
  # U0  is the initial label matrix m*c

  # Output
  # y     is the label vector of n samples n*1
  # label is the label vector of m anchors m*1
  # U     is the label matrix of m anchors m*c
  # iter  is the number of iterations
  # obj   is the objective function value
  # The code is translated by GPT-4

  n <- nrow(B)
  m <- ncol(B)
  U <- U0

  # store once
  aa <- colSums(U)
  label <- apply(U, 1, which.max)
  BBB <- 2 * (t(B) %*% B)
  XX <- diag(BBB) / 2
  BBUU <- BBB %*% U # BBUU(i, :) bh'Bul
  ybby <- diag(t(U) %*% BBUU / 2)

  # compute Initial objective function value
  Label0 <- apply(B %*% U0, 1, which.max)
  obj <- sum(ybby^(1 / 2))

  for (iter in 1:30) {
    for (i in 1:m) {
      mm <- label[i]
      if (aa[mm] == 1) {
        next
      }

      V2 <- ybby + (BBUU[i, ] + XX[i]) * (1 - U[i, ])
      V1 <- ybby - (BBUU[i, ] - XX[i]) * U[i, ]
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

  FM <- B %*% U # membership matrix F
  y <- apply(FM, 1, which.max)

  return(list(y = y, label = label, U = U, iter = iter, obj = obj, FM = FM))
}

# Example usage
# B <- matrix(runif(100), 10, 10)  # Replace with proper input
# U0 <- matrix(sample(0:1, 100, replace = TRUE), 10, 10)  # Replace with proper input
# result <- FCAG(B, U0)
# print(result)

# FCAG_OP <- function(B, U0) {
#   # Input
#   # B   anchor graph n*m
#   # U0  is the initial label matrix m*c
#
#   # Output
#   # y     is the label vector of n samples n*1
#   # label is the label vector of m anchors m*1
#   # U     is the label matrix of m anchors m*c
#   # iter  is the number of iterations
#   # obj   is the objective function value
#
#   library(parallel)
#
#   n <- nrow(B)
#   m <- ncol(B)
#   U <- U0
#
#   # store once
#   aa <- colSums(U)
#   label <- apply(U, 1, which.max)
#   BBB <- 2 * tcrossprod(B)
#   XX <- diag(BBB) / 2
#   BBUU <- BBB %*% U  # BBUU(i, :) bh'Bul
#   ybby <- diag(t(U) %*% BBUU / 2)
#
#   # compute Initial objective function value
#   Label0 <- apply(B %*% U0, 1, which.max)
#   obj <- sum(ybby^(1/2))
#
#   cl <- makeCluster(detectCores() - 1)
#   clusterExport(cl, varlist = c("BBB", "XX", "U", "m", "aa", "label", "ybby", "BBUU"))
#
#   for (iter in 1:30) {
#     # 并行计算每个 anchor 的更新
#     results <- parLapply(cl, 1:m, function(i) {
#       mm <- label[i]
#       if (aa[mm] == 1) return(list())
#
#       V2 <- ybby + (BBUU[i, ] + XX[i]) * (1 - U[i, ])
#       V1 <- ybby - (BBUU[i, ] - XX[i]) * U[i, ]
#       delta <- sqrt(V2) - sqrt(V1)
#       q <- which.max(delta)
#
#       if (mm != q) {
#         aa[q] <- aa[q] + 1
#         aa[mm] <- aa[mm] - 1
#         ybby[mm] <- V1[mm]
#         ybby[q] <- V2[q]
#         U[i, mm] <- 0
#         U[i, q] <- 1
#         label[i] <- q
#         BBUU[, mm] <- BBUU[, mm] - BBB[, i]
#         BBUU[, q] <- BBUU[, q] + BBB[, i]
#       }
#
#       return(list(aa = aa, ybby = ybby, BBUU = BBUU, U = U, label = label))
#     })
#
#     # 整合并行计算结果
#     for (res in results) {
#       if (length(res) > 0) {
#         aa <- res$aa
#         ybby <- res$ybby
#         BBUU <- res$BBUU
#         U <- res$U
#         label <- res$label
#       }
#     }
#
#     # compute objective function value
#     obj <- c(obj, sum(ybby^(1/2)))
#     if (iter > 1 && abs(obj[iter + 1] - obj[iter]) < 10^-6) {
#       break
#     }
#   }
#
#   stopCluster(cl)
#
#   F <- B %*% U
#   y <- apply(F, 1, which.max)
#
#   return(list(y = y, label = label, U = U, iter = iter, obj = obj))
# }
