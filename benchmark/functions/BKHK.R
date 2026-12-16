# library(ggplot2)
# test data
# sigma <- matrix(c(1,0,0,1), ncol=2)
# test_data <- do.call("rbind", lapply(
#   X = list(
#     c1 = c(1, 2),
#     c2 = c(5, 1),
#     c3 = c(2, 6),
#     c4 = c(4, 5)
#   ),
#   FUN = function(x)
#     mvtnorm::rmvnorm(
#       n = 100,
#       mean = x,
#       sigma = sigma
#     )
# ))
# rownames(test_data) <- paste0("S",1:nrow(test_data))
# colnames(test_data) <- c("c1","c2")
# plot(test_data)
# rm(sigma)
# 
# X <- t(test_data)

# 计算距离矩阵，行为样本，列为簇
#' calculate distance between sample and center
#'
#' @param a matrix with row feature and column sample
#' @param b matrix with row feature and column center
#'
#' @return one-hot matrix with 2 column
L2_distance_1 <- function(a,b,aa) {
  if(nrow(a) == 1) { # 如果输入数据 a 或 b 是单行（如 1 × n），在下方补零扩展为 2 × n 矩阵。
    a <- rbind(a,matrix(data = 0,nrow = 1,ncol = ncol(a)))
    b <- rbind(b,matrix(data = 0,nrow = 1,ncol = ncol(b)))
  }
  
  bb <- colSums(b * b) # 计算 b 每列的平方和 (1×m 向量)
  ab <- t(a) %*% b # 计算 a 和 b 的点积 (n×m 矩阵)
  
  as.matrix(aa) |> head()
  n <- length(aa) # 样本数量
  m <- length(bb) # 数据维度（变量数）
  d <- matrix(data = rep(aa,m),ncol = m) +
    matrix(data = rep(bb,n),nrow = n,byrow = TRUE) -
    2 * ab
  return(d)
}

#' Balanced K-means Clustering with One-hot Matrix Initialization
#'
#' Performs balanced k-means clustering to divide samples into two clusters of approximately equal size.
#' Uses a one-hot encoded label matrix (one-hot matrix) as initialization and iteratively updates cluster assignments.
#'
#' @param X A numeric matrix where rows represent features (dimensions) and columns represent samples.
#' @param ratio Numeric value specifying the proportion of samples assigned to the first cluster. Default is 0.5.
#'               Must be <= 0.5; otherwise an error is thrown.
#' @param InitF Optional initial one-hot encoded label matrix of dimension \code{n x 2}. If NULL, random initialization is performed.
#' @param seed Optional integer seed for random number generator to ensure reproducibility when initializing labels randomly.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{centre}: A numeric matrix of cluster centers with dimensions \code{(nrow(X), 2)}.
#'   \item \code{ohm}: The final one-hot encoded label matrix of dimension \code{(n, 2)}.
#'   \item \code{y}: A vector of length \code{n} with cluster labels (1 or 2).
#' }
BalancedKM_with_one_XX <- function(X, ratio = NULL, InitF = NULL, seed = NULL) {
  class_num <- 2 # 类别数
  n <- ncol(X) # 样本数量
  
  if(is.null(ratio)) ratio <- 0.5
  if(is.null(InitF)) {
    if(!is.null(seed)) set.seed(seed)
    repeat {
      StartInd <- sample(x = 1:class_num,size = n, replace = TRUE) |>
        as.factor() # 随机指定标签
      if(length(levels(StartInd)) != 1) break # 如果StartInd均为同一类，那么下一行程序会报错
    }
    InitF <- model.matrix(~ StartInd -1) # 将标签向量转为标签矩阵
  }
  if(ratio > 0.5) stop("ratio should not larger than 0.5")
  # if(ratio < 0) ratio <- 0
  
  a <- floor(n*ratio) # 第一簇样本数量
  b <- n - a # 第二簇样本数量
  
  F <- InitF
  aa <- colSums(X * X) # 每个样本的平方和，即与原点的距离
  last <- InitF[,1]
  
  for(i in 1:100) {
    centre <- X %*% F %*% solve(t(F) %*% F) # 计算两个簇中心，行为维度，列为簇
    Q <- L2_distance_1(a = X, b = centre, aa = aa) # 计算每个样本分别与两个簇的聚类中心的距离
    q <- Q[,1] - Q[,2] # 样本与簇1的距离减与簇2的距离，越小越偏向第一簇
    idx <- order(q) # 从小到大排序的索引
    
    # 更新标签矩阵F
    F[,1] <- 0
    F[idx[1:a],1] <- 1 # q最小的前一半样本划分到簇1
    F[,2] <- 1 - F[,1]
    
    if(all(F[,1] == last)) break # 若标签未变则停止循环
    last <- F[,1]
  }
  
  # 将F转为标签向量
  y <- F[,1]
  y[y == 0] <- 2
  
  return(list(centre = centre, F = F, y = y))
}

# results <- BalancedKM_with_one_XX(X = X,ratio = 0.5)
# data.frame(t(Xsub),results$y) |>
#   ggplot(mapping = aes(x = c1, y = c2, colour = results.y)) +
#   geom_point()

# k <- 2

resolve_bkhk_layers <- function(n_cells, layers = NULL) {
  if (!is.numeric(n_cells) || length(n_cells) != 1L || !is.finite(n_cells) ||
      n_cells < 4L || n_cells != floor(n_cells)) {
    stop("BKHK requires at least four cells")
  }
  if (is.null(layers)) {
    layers <- round(0.5 * log2(n_cells))
  }
  if (!is.numeric(layers) || length(layers) != 1L || !is.finite(layers) ||
      layers < 1L || layers != floor(layers)) {
    stop("BKHK layers must be a positive integer")
  }
  # Each leaf needs at least two cells for representative selection.
  as.integer(min(layers, 10L, floor(log2(n_cells)) - 1L))
}

hKM <- function(X, k = NULL, seed = NULL) {
  # X是矩阵，不能是稀疏矩阵类
  # k是层数
  d <- nrow(X) # 维度
  n <- ncol(X) # 样本数量
  k <- resolve_bkhk_layers(n, k)
  y <- rep(1,n) # 初始标签
  for(i in 1:k) {
    centres <- matrix(nrow = d, ncol = 2^i)
    y2 <- rep(0,n)
    for(j in sort(unique(y))) {
      id <- which(y == j)
      Xsub <- X[,id]
      results <- BalancedKM_with_one_XX(X = Xsub,seed = seed)
      y2[id] <- results$y + 2*(j-1)
      centres[,(2*j-1):(2*j)] <- results$centre
    }
    y <- y2
  }
  return(list(y = y, centres = centres))
}

# results <- hKM(X = X, k = k)
# data.frame(t(X), label = factor(results$y)) |>
#   ggplot(mapping = aes(x = c1, y = c2, colour = label)) +
#   geom_point()

select_anchor <- function(X, y, centres) {
  clusters <- unique(y)
  anchors <- rep(x = 0,length(clusters))
  for(i in sort(clusters)) {
    id <- which(y == i)
    Xsub <- X[,id]
    d <- colSums((Xsub - centres[,i])^2)
    anchors[i] <- id[which.min(d)]
  }
  return(anchors)
}

# Refine an existing anchor set in feature space (features x cells).
replace_anchors_by_density <- function(X, anchors, k = 10L,
                                       replacement_fraction = 0.1,
                                       protect_isolated = TRUE,
                                       epsilon = 1e-8) {
  if (!is.matrix(X) || !is.numeric(X) || !nrow(X) || any(!is.finite(X))) {
    stop("X must be a finite numeric feature-by-cell matrix")
  }
  n <- ncol(X)
  if (!is.numeric(anchors) || !length(anchors) || any(!is.finite(anchors)) ||
      any(anchors != floor(anchors) | anchors < 1L | anchors > n) ||
      anyDuplicated(anchors)) {
    stop("anchors must contain unique cell indices")
  }
  if (length(k) != 1L || !is.finite(k) || k < 1L || k != floor(k)) {
    stop("k must be a positive integer")
  }
  if (length(replacement_fraction) != 1L || !is.finite(replacement_fraction) ||
      replacement_fraction < 0 || replacement_fraction > 1) {
    stop("replacement_fraction must be between 0 and 1")
  }
  if (!is.logical(protect_isolated) || length(protect_isolated) != 1L ||
      is.na(protect_isolated) || length(epsilon) != 1L ||
      !is.finite(epsilon) || epsilon <= 0) {
    stop("protect_isolated must be TRUE or FALSE, and epsilon must be positive")
  }

  limit <- floor(length(anchors) * replacement_fraction)
  if (limit == 0L || length(anchors) < 2L || length(anchors) == n) {
    return(anchors)
  }

  cells <- t(X)
  cell_ids <- seq_len(n)
  k <- min(k, n - 1L)
  neighbors <- RANN::nn2(cells, k = k + 1L)
  first_k <- seq_len(k)
  self_included <- rowSums(neighbors$nn.idx[, first_k, drop = FALSE] == cell_ids) > 0L
  # The self-distance is zero. If it occupied a slot, include the extra neighbor.
  distance_sum <- rowSums(neighbors$nn.dists[, first_k, drop = FALSE]) +
    self_included * neighbors$nn.dists[, k + 1L]
  density <- 1 / (distance_sum / k + epsilon)

  for (step in seq_len(limit)) {
    nearest <- RANN::nn2(cells[anchors, , drop = FALSE], query = cells, k = 2L)
    delta <- nearest$nn.dists[, 1L]
    self_rows <- anchors[anchors[nearest$nn.idx[anchors, 1L]] == anchors]
    delta[self_rows] <- nearest$nn.dists[self_rows, 2L]
    score <- density * delta

    candidates <- setdiff(cell_ids, anchors)
    candidate <- candidates[which.max(score[candidates])]
    eligible <- seq_along(anchors)
    if (protect_isolated) {
      anchor_delta <- delta[anchors]
      eligible <- which(anchor_delta <= stats::median(anchor_delta))
    }
    replace_at <- eligible[which.min(score[anchors[eligible]])]
    if (score[candidate] <= score[anchors[replace_at]]) break
    anchors[replace_at] <- candidate
  }
  anchors
}

# anchors <- select_anchor(X = X, y = results$y, centres = results$centres)
# y <- results$y
# y[anchors] <- 5
# y <- c(y,rep(6,4))
# data.frame(t(cbind(X,results$centres)), label = factor(y)) |>
#   ggplot(mapping = aes(x = c1, y = c2, colour = label)) +
#   geom_point()

# 如何确定k？
