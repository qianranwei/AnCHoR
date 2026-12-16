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


calc_ari <- function(true_labels, predicted_labels) {
  true_id <- which(!is.na(true_labels))
  pred_id <- which(!is.na(predicted_labels))
  id <- intersect(true_id, pred_id)
  value <- aricode::ARI(true_labels[id], predicted_labels[id])
  return(value)
}

# 定义计算 Purity 的函数
calc_purity <- function(true_labels, pred_clusters) {
  # 生成混淆矩阵
  conf_matrix <- table(true_labels, pred_clusters)

  # 提取每个聚类（列）的最大值并求和，除以总样本数
  purity_score <- sum(apply(conf_matrix, 2, max)) / length(true_labels)

  return(purity_score)
}

calc_label_accuracy <- function(true_labels, predicted_labels) {
  stopifnot(length(true_labels) > 0L, length(true_labels) == length(predicted_labels),
            !anyNA(true_labels))
  truth <- as.character(true_labels)
  prediction <- as.character(predicted_labels)
  mean(!is.na(prediction) & prediction == truth)
}

# Accuracy for unsupervised cluster IDs.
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

# calc_precision_fpc <- function(true_labels, pred_labels) {
#   true_id <- which(!is.na(true_labels))
#   pred_id <- which(!is.na(pred_labels))
#   id <- intersect(true_id, pred_id)
#   actual <- true_labels[id]
#   predict <- pred_labels[id]

#   res <- fpc::cluster.stats(
#     d = NULL,
#     clustering = predict,
#     alt.clustering = actual
#   )

#   # 5. 计算 Accuracy
#   accuracy_score <- res$precision

#   return(precision_score)
# }

calc_f1 <- function(true_labels, pred_labels) {
  # 假设数据
  true_id <- which(!is.na(true_labels))
  pred_id <- which(!is.na(pred_labels))
  id <- intersect(true_id, pred_id)
  actual <- true_labels[id]
  predict <- pred_labels[id]

  # 建立混淆矩阵
  conf_matrix <- table(Predicted = predict, Actual = actual)

  # 提取指标
  tp <- conf_matrix[2, 2] # 真阳性
  fp <- conf_matrix[2, 1] # 假阳性
  fn <- conf_matrix[1, 2] # 假阴性

  precision <- tp / (tp + fp)
  recall <- tp / (tp + fn)

  f1_score <- 2 * (precision * recall) / (precision + recall)
  return(f1_score)
}
