#' Refine Cell Label Use KNN
#'
#' @param mat cell feature matrix.
#' @param label cell labels.
#' @param radius cell radius area.
#'
#' @return A character of cell labels
refine_label_knn <- function(mat, label, radius = 50) {
  dist_mat <- dist(mat) |> as.matrix() # 计算样本间距离矩阵，默认欧氏距离
  apply(dist_mat, MARGIN = 1, function(x) {
    neigh_label <- label[order(x)[1:radius]] # 取距离最近的radius个样本的标签
    table(neigh_label) |> which.max() |> names() # 将出现次数最多的标签设定为该样本的新标签
  })
}


#' Title
#'
#' @param features a data frame of features
#' @param label label vector
#'
#' @return
#' @export
#'
#' @examples
refine_label_svm <- function(features, label) {
  df <- data.frame(features, label = RES$pred)
  model <- e1071::svm(label ~ ., data = df, kernel = "radial")
  svm_refine <- predict(model, df)
  return(svm_refine)
}
