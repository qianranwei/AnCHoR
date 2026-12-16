# 安装和加载必要的包
# install.packages("mclust")
# install.packages("cluster")
# install.packages("entropy")
# install.packages("clue")

# library(clue) # For ACC
# library(mclust)   # For ARI
# library(cluster)  # For Silhouette Score
# library(entropy) # For NMI
# library(aricode) # For NMI

# # 创建示例数据集并进行聚类
# set.seed(123)
# data <- matrix(rnorm(200), nrow = 100, ncol = 2)
# true_labels <- rep(1:2, each = 50)
# kmeans_result <- kmeans(data, centers = 2)
# predicted_labels <- kmeans_result$cluster

# 计算 NMI
calc_nmi <- function(true_labels, predicted_labels) {
  true_id <- which(!is.na(true_labels))
  pred_id <- which(!is.na(predicted_labels))
  id <- intersect(true_id, pred_id)
  value <- aricode::NMI(true_labels[id], predicted_labels[id])
  return(value)
}

calc_ami <- function(true_labels, predicted_labels) {
  true_id <- which(!is.na(true_labels))
  pred_id <- which(!is.na(predicted_labels))
  id <- intersect(true_id, pred_id)
  value <- aricode::AMI(true_labels[id], predicted_labels[id])
  return(value)
}

# nmi_score <- nmi(true_labels, predicted_labels)
# print(paste("NMI:", nmi_score))

# 计算 ARI
calc_ari <- function(true_labels, predicted_labels) {
  true_id <- which(!is.na(true_labels))
  pred_id <- which(!is.na(predicted_labels))
  id <- intersect(true_id, pred_id)
  value <- aricode::ARI(true_labels[id], predicted_labels[id])
  return(value)
}

# ari_score<- ari(true_labels, predicted_labels)
# print(paste("ARI:", ari_score))

# 计算 Silhouette Score
# silhouette<-function(predicted_labels, data){
#   silhouette_values <- cluster::silhouette(predicted_labels, dist(data))
#   silhouette_score <- mean(silhouette_values[, 3])
#   return(silhouette_score)
# }

# silhouette_score<-silhouette(predicted_labels, data)
# print(paste("Silhouette Score:", silhouette_score))

# 计算 Homogeneity Score
homogeneity_score <- function(true_labels, predicted_labels) {
  contingency_table <- table(true_labels, predicted_labels)
  max_class <- apply(contingency_table, 2, max)
  homogeneity <- sum(max_class) / length(true_labels)
  return(homogeneity)
}

# homogeneity <- homogeneity_score(true_labels, predicted_labels)
# print(paste("Homogeneity Score:", homogeneity))

# accuracy <- function(true_labels, predicted_labels) {
#   contingency_table <- table(true_labels, predicted_labels) # 创建混淆矩阵
#   optimal_matching <- clue::solve_LSAP(contingency_table, maximum = TRUE)# 使用匈牙利算法找到最佳匹配
#   # 根据最佳匹配计算 ACC
#   matched_labels <- predicted_labels
#   for (i in 1:length(optimal_matching)) {
#     matched_labels[predicted_labels == i] <- optimal_matching[i]
#   }
#   acc <- sum(matched_labels == true_labels) / length(true_labels)
#   return(acc)
# }

# 计算 Purity 指标的函数
calculate_purity <- function(true_labels, predicted_labels) {
  # 将标签转换为因子
  true_labels <- as.factor(true_labels)
  predicted_labels <- as.factor(predicted_labels)

  # 创建一个表格，行表示真实标签，列表示预测标签
  contingency_table <- table(true_labels, predicted_labels)

  # 对于每个预测类别，找到包含最多真实类别的数量
  max_in_clusters <- apply(contingency_table, 2, max)

  # 计算 Purity
  purity <- sum(max_in_clusters) / length(true_labels)

  return(purity)
}

# 首次使用需要安装 clue 包
# install.packages("clue")
library(clue)

# 定义计算 Accuracy 的函数
calc_accuracy <- function(true_labels, pred_clusters) {
  # 确保输入为因子型
  true_labels <- as.factor(true_labels)
  pred_clusters <- as.factor(pred_clusters)

  # 1. 生成混淆矩阵 (行: 真实标签, 列: 预测聚类)
  conf_matrix <- table(true_labels, pred_clusters)

  # 2. 将混淆矩阵补齐为方阵 (匈牙利算法要求方阵)
  n_row <- nrow(conf_matrix)
  n_col <- ncol(conf_matrix)
  max_dim <- max(n_row, n_col)

  square_matrix <- matrix(0, nrow = max_dim, ncol = max_dim)
  square_matrix[1:n_row, 1:n_col] <- conf_matrix

  # 3. 求解最大权匹配
  # solve_LSAP 默认求解最小成本，因此我们将矩阵取负数转化为求最大值
  cost_matrix <- max(square_matrix) - square_matrix
  optimal_mapping <- clue::solve_LSAP(cost_matrix)

  # 4. 根据最优映射提取正确匹配的细胞总数
  correct_matches <- sum(square_matrix[cbind(
    seq_len(max_dim),
    optimal_mapping
  )])

  # 5. 计算 Accuracy
  accuracy_score <- correct_matches / length(true_labels)

  return(accuracy_score)
}

# 定义计算 Purity 的函数
calc_purity <- function(true_labels, pred_clusters) {
  # 生成混淆矩阵
  conf_matrix <- table(true_labels, pred_clusters)

  # 提取每个聚类（列）的最大值并求和，除以总样本数
  purity_score <- sum(apply(conf_matrix, 2, max)) / length(true_labels)

  return(purity_score)
}

evalution_metric <- function(true.label, pred) {
  return(list(
    #acc=accuracy(true.label,pred),
    ari_value = ari(true.label, pred),
    nmi_value = nmi(true.label, pred),
    pur = calculate_purity(true.label, pred),
    hs = homogeneity_score(true.label, pred)
  ))
}

# 单细胞数据轮廓系数
# library(cluster)
silhouette_score <- function(seu_obj, cell_labels) {
  seu_obj <- NormalizeData(seu_obj)
  LayerData(seu_obj, layer = "data") |> t() |> dist()
  silhouette_values <- cluster::silhouette(labels, dist(data))
  # mean_silhouette_score <- mean(silhouette_values[, 3])
  return(silhouette_values)
}

# library(reshape2)
# library(ggplot2)

# similarity_visualization<-function(similarity_op){
#   # similarity_df <- melt(similarity_op)
#   #
#   # # 绘制热图
#   # ggplot(similarity_df, aes(Var1, Var2, fill = value)) +
#   #   geom_tile() +
#   #   scale_fill_gradient(low = "white", high = "blue") +
#   #   labs(x = "Samples A", y = "Samples B", fill = "Similarity") +
#   #   theme_minimal() +
#   #   theme(axis.text.x = element_text(angle = 45, hjust = 1))
#   #
#   #
#   # 将相似度矩阵转换为向量
#   similarity_values <- as.vector(similarity_op)
#
#   # 绘制直方图
#   p<-ggplot(data.frame(similarity_values), aes(x = similarity_values)) +
#     geom_histogram(binwidth = 0.005, fill = "blue", color = "black", alpha = 0.7) +
#     labs(title = "Distribution of Cosine Similarity Values",
#          x = "Cosine Similarity",
#          y = "Count") +
#     theme_minimal()
#   print(p)
#   return(p)
# }

# euclidean_distance <- function(vec1, vec2) {
#   sqrt(sum((vec1 - vec2)^2))
# }

# compute_euclidean_distance <- function(data1, data2) {
#   dist_matrix <- apply(data1, 2, function(col1) {
#     apply(data2, 2, function(col2) {
#       euclidean_distance(col1, col2)
#     })
#   })
#   return(t(dist_matrix))
# }

# compute_cosine_distance<-function(samples_A, samples_B){
#   # 计算样本集合 A 和 B 的行范数（L2 范数）
#   norm_samples_A <- sqrt(colSums(samples_A^2))
#   norm_samples_B <- sqrt(colSums(samples_B^2))
#
#   # 计算相似度矩阵
#   cosine_similarity_op <- (t(samples_A) %*% samples_B) / (norm_samples_A %*% t(norm_samples_B))
# }

# library(FNN)
#' Title
#' 保留矩阵每行最大的K个值，其余赋值为0
#'
#' @param W
#' @param K
#'
#' @return
#' @export
#'
#' @examples
# knnSparse <- function(W, K) {
#   # 获取矩阵的行数和列数
#   n_rows <- nrow(W)
#   n_cols <- ncol(W)
#
#   # 对每一行进行降序排序，得到排序后的索引
#
#
#   # 初始化稀疏矩阵
#   W_knn <- matrix(0, n_rows, n_cols)
#   dim(W_knn)
#
#   # 使用apply函数替代for循环
#   # W_knn <- t(apply(1:n_rows, 1, function(ii) {
#   #   row <- numeric(n_cols)
#   #   row[idx_knn[ii, 1:K]] <- W[ii, idx_knn[ii, 1:K]]
#   #   return(row)
#   # }))
#
#   W_knn <- apply(W, 1, FUN = search_k,K,n_cols) |> t()
#   return(W_knn)
# }

# search_k<-function(w,k,cols){
#   idx <- order(w, decreasing = TRUE)
#   row <- numeric(cols)
#   row[idx[1:k]] <- w[idx[1:k]]
#   return(row)
# }

# addNAME<-function(data){
#   if(is.null(colnames(data))){
#     ncols<-dim(data)[2]
#     colnames(data)<-paste0(rep('cell_',ncols),1:ncols)
#   }
#   if(is.null(row.names(data))){
#     nrows<-dim(data)[1]
#     row.names(data)<-paste0(rep('gene_',nrows),1:nrows)
#   }
#   return(data)
# }

# bipartite
# construct_bipartite_graph <- function(sample.matrix, anchor.matrix, k = NULL) {
#   n <- ncol(sample.matrix)
#   m <- ncol(anchor.matrix)
#
#   if(k > m) stop("k must be samller than m")
#
#   # square of Euclidean distance
#   sed <- apply(
#     anchor.matrix,MARGIN = 2,
#     FUN = function(x) {
#       (sample.matrix - x)^2 |> colSums()
#     }
#   )
#
#   # Bipartite Graph Matrix
#   d_w_kp1 <- apply(sed,MARGIN = 1,FUN = function(x) sort(x)[k+1]) # x_i与W_{k+1}的距离
#
#   # d(x_i,w_{k+1})
#   d_w_kp1_m <- matrix(d_w_kp1,nrow = n,ncol = m)
#   d_w_kp1_m[sed >= d_w_kp1] <- 0
#
#   # sum(d(x_i,w_h)) h=1,2,...,k
#   d_w_1_K <- sed
#   d_w_1_K[sed >= d_w_kp1] <- 0
#   sum_d_w_1_K <- rowSums(d_w_1_K)
#
#   bgm <- (d_w_kp1_m - d_w_1_K)/(k*d_w_kp1 - sum_d_w_1_K)
#   return(bgm)
# }

# mat <- GetTissueCoordinates(st)[, 1:2]
# identical(rownames(mat),gt$V1)
# label <- gt$ground_truth
# refine_label <- function(mat, label, radius = 50) {
#   dist_mat <- dist(mat) |> as.matrix() # 计算样本间距离矩阵，默认欧氏距离
#   apply(dist_mat, MARGIN = 1, function(x) {
#     neigh_label <- label[order(x)[1:radius]] # 取距离最近的radius个样本的标签
#     table(neigh_label) |> which.max() |> names() # 将出现次数最多的标签设定为该样本的新标签
#   })
# }

detect_outliers_iqr <- function(x, multiplier = 1.5, na.rm = TRUE) {
  # """
  # 使用四分位间距（IQR）方法检测离群值
  #
  # 参数:
  # x: 数值向量或数据框中的数值列
  # multiplier: IQR乘数，默认为1.5（轻度离群），可设为3（极端离群）
  # na.rm: 是否移除缺失值，默认为TRUE
  #
  # 返回值:
  # 逻辑向量，TRUE表示该位置的值是离群值
  # """

  # 输入验证
  if (!is.numeric(x)) {
    stop("输入必须是数值向量")
  }

  # 移除缺失值（如果需要）
  if (na.rm) {
    x_clean <- x[!is.na(x)]
  } else {
    if (any(is.na(x))) {
      stop("数据中包含缺失值，请设置na.rm = TRUE")
    }
    x_clean <- x
  }

  # 检查数据长度
  if (length(x_clean) < 4) {
    warning("数据点太少，无法可靠计算四分位数")
    return(rep(FALSE, length(x)))
  }

  # 计算四分位数
  Q1 <- quantile(x_clean, 0.25)
  Q3 <- quantile(x_clean, 0.75)
  IQR_val <- Q3 - Q1

  # 计算离群值边界
  lower_bound <- Q1 - multiplier * IQR_val
  upper_bound <- Q3 + multiplier * IQR_val

  # 检测离群值
  is_outlier <- (x < lower_bound) | (x > upper_bound)

  return(is_outlier)
}

# spatial_dist_mat <- dist(coordinate) |> as.matrix()
# nnid <- apply(spatial_dist_mat, MARGIN = 1, function(x) {
#   return(order(x)[1:knnmeans]) # 取距离最近的knnmeans个样本的id
# })
# nnid <- rbind(1:n,nnid)
# nnid <- nnid |> as.integer()
# features_df <- rowsum(features_df[nnid,],rep(1:n, each = (knnmeans+1)))/(knnmeans+1)

spatial_nn_mean <- function(cell_features, coord, radius) {
  # spatial nearst neighber mean
  # feature: 行是样本，列是特征
  # coord 行是样本，列是特征

  spatial_dist <- dist(coord) |> as.matrix()
  nnid_list <- apply(spatial_dist < radius, MARGIN = 1, which)
  nnid <- unlist(nnid_list, use.names = FALSE)
  nn_num <- sapply(nnid_list, length) # 临近数量
  mean_features <- rowsum(
    cell_features[nnid, ],
    rep(1:nrow(cell_features), nn_num)
  ) /
    nn_num
  return(mean_features)
}

# 求平均的几种方法
# # 方法一-----
# peakRAM::peakRAM({
#   mean_features <- rowsum(
#     as.matrix(cell_features[nnid, ]),
#     rep(1:num, nn_num)
#   ) /
#     nn_num
# })

# # 方法二-----
# peakRAM::peakRAM({
#   mean_features_1 <- crossprod(
#     Matrix::sparseMatrix(
#       i = seq_along(rep(1:num, nn_num)),
#       j = rep(1:num, nn_num),
#       x = 1,
#       dims = c(length(rep(1:num, nn_num)), num)
#     ),
#     cell_features[nnid, ]
#   ) /
#     nn_num
# })

# # 方法三-----
# peakRAM::peakRAM({
#   mean_features_2 <-
#     (Matrix::sparseMatrix(
#       i = rep(1:num, nn_num),
#       j = seq_along(rep(1:num, nn_num)),
#       x = 1,
#       dims = c(num, length(rep(1:num, nn_num)))
#     ) %*%
#       cell_features[nnid, ]) /
#     nn_num
# })

# # 方法四-----
# peakRAM::peakRAM({
#   mean_features_3 <- apply(nn_order[1:7, ], MARGIN = 2, FUN = function(x) {
#     cell_features[x, ] |> colMeans()
#   })
# })

# 空间权重矩阵
moran1_weight_matrix <- function(coordinate, knn = NULL, radius = NULL) {
  n <- nrow(coordinate) # 样本数量

  cell_dist <- stats::dist(coordinate)

  if (!is.null(radius)) {
    # 邻近为1法
    cell_dist <- cell_dist |> as.matrix()
    W_logi <- cell_dist < radius
    W <- matrix(0, nrow = n, ncol = n)
    W[W_logi] <- 1
    diag(W) <- 0
    # W |> rowSums() |> table()
  } else if (!is.null(knn)) {
    # 反向最大最小归一化
    dmax <- max(cell_dist) # 最大距离
    dmin <- min(cell_dist) # 最小距离
    W <- as.matrix((dmax - cell_dist) / (dmax - dmin))
    wk <- apply(W, MARGIN = 1, FUN = function(x) {
      sort(x, decreasing = TRUE)[knn]
    }) # 第k达的权重
    # 小于wk的都赋值为0
    W[W < wk] <- 0
  }

  # 距离转为标准正态的密度值
  W <- as(W, "dgCMatrix")
  return(W)
}

moran1 <- function(W, x) {
  n <- length(x)
  d <- as.matrix(x - mean(x))
  if (sum(d) == 0) {
    return(NA)
  }
  M <- d %*% t(d)
  B <- diag(M) |> sum()
  A <- sum(W * M)
  return((n * A) / (sum(W) * B))
  # return(n/sum(W) * A/B)
}

#' multi-feature moran'I
#'
#' @param W
#' @param feature_matrix row: sample, col: feature
#'
#' @return
#' @export
#'
#' @examples

multi_moran1 <- function(W, feature_matrix, batch = 1000) {
  m <- ncol(feature_matrix)
  N <- nrow(feature_matrix)

  W_Tsparse <- as(W, "TsparseMatrix")
  W_sum <- length(W_Tsparse@i)

  morans <- rep(NA, m)
  names(morans) <- colnames(feature_matrix)
  for (i in 1:ceiling(m / batch)) {
    feature_matrix_sub <- feature_matrix[,
      (batch * (i - 1) + 1):min((batch * i), m)
    ]
    feature_diff <- t(t(feature_matrix_sub) - colMeans(feature_matrix_sub))
    A <- colSums(
      feature_diff[W_Tsparse@i + 1, ] * feature_diff[W_Tsparse@j + 1, ]
    )
    B <- colSums(feature_diff^2)
    morans[(batch * (i - 1) + 1):min((batch * i), m)] <- N / W_sum * A / B
  }
  return(morans)
}


plot_anchor <- function(
  seurat_object,
  cells,
  coord_type = "umap",
  color_other = "#2A9EB5"
) {
  cell_id <- match(cells, colnames(seurat_object))
  anchors <- rep("other", ncol(seurat_object))
  anchors[cell_id] <- "anchor"
  Idents(seurat_object) <- anchors
  if (coord_type == "umap") {
    p <- DimPlot(
      seurat_object,
      reduction = "umap",
      cols = c("other" = color_other, "anchor" = "red")
    )
  } else if (coord_type == "spatial") {
    p <- SpatialDimPlot(
      seurat_object,
      cols = c("other" = color_other, "anchor" = "red")
    )
  }
  return(p)
}

get_anchor_level <- function(x) resolve_bkhk_layers(x)
