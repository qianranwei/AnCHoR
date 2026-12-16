scFCAG <- function(Data, n.clusters,
                   anchor_quantile, anchor_num = NULL, anchor_method = "BKHK",
                   neighbor_anchor_quantile = 0.1, k = NULL,distance_method = "euclidean",
                   seed = 123) {
  # Data d × n matrix，d dim,n sample
  # n.clusters 类数目
  # anchor_num 为 BKHK 层数，NULL 时按细胞数自动设置
  # k 最邻近锚点数量
  
  n <- ncol(Data) # 样本数量
  
  # 筛选锚点
  if(anchor_method %in% c("BKHK", "BKHK_density")) {
    anchor_results <- hKM(X = Data, k = anchor_num, seed = seed) # 平衡层次k-means聚类，分为均匀的2^k个簇
    anchors <- select_anchor(
      X = Data, y = anchor_results$y, centres = anchor_results$centres
    ) # 选择与各聚类中心最近的样本为锚点
    if(anchor_method == "BKHK_density") {
      anchors <- replace_anchors_by_density(X = Data, anchors = anchors)
    }
  } else if(anchor_method == "DPC") {
    
  }
  
  anchor_matrix <- Data[,anchors] # 锚点数据
  sample_matrix <- Data[,setdiff(1:n,anchors)] # 样本数据
  
  # 相似矩阵，二分图-----
  bgm <- construct_bipartite_graph(
    sample.matrix = sample_matrix,
    anchor.matrix = anchor_matrix,
    quantile_anchor = neighbor_anchor_quantile,
    method = distance_method,
    k = k # 最邻近锚点数量
  )
  
  # 标签矩阵-----
  if(!is.null(seed)) set.seed(seed)
  labels <- sample(
    x = 1:n.clusters,
    size = length(anchors),
    replace = TRUE
  ) |> factor()
  label_matrix <- model.matrix(~ labels - 1)
  
  RES <- FCAG(bgm, label_matrix)
  
  # 聚类结果-----
  pred <- rep(NA, n)
  pred[setdiff(1:n,anchors)] <- RES$y # unique(true.label)[RES$y]
  pred[anchors] <- RES$label # unique(true.label)[RES$label]
  
  RES$pred <- as.factor(pred)
  RES$anchor_id <- anchors
  
  return(RES)
}


# st.data <- LayerData(st,assay = "Spatial",layer = "counts")
# st.data <- Embeddings(st,reduction = "pca") |> t()
# spatial.coordinate <- GetTissueCoordinates(st)[,1:2] |> as.matrix() |> t()

# 方法1
stFCAG1 <- function(mat, coordinate, n.clusters, 
                    cluster_feature = "pca", pca_num,
                    spatial_weight_knn = NULL, moran_threshold = NULL,
                    anchor_method = "BKHK",
                    anchor_feature, anchor_layers = NULL, anchor_knn = NULL, anchor_quantile = NULL,
                    nnmeans = FALSE, knnmeans = 6,
                    expr_bi_graph_method = "euclidean",
                    SRIBG = FALSE, wbg = 0.5,
                    refine_label = NULL, feature_refine = NULL, seed = 123) {
  # mat d × n matrix，d dim,n sample
  # coordinate data frame of spot, row: sample; col: coordinate
  # n.clusters 类数目
  # m 锚点数量2^m
  # k 最邻近锚点数量
  # anchor_feature 用于选锚点的特征，Expr, coord
  # bi_graph_feature 用于构建二分图的特征
  # expr_bi_graph_method 用于构建表达特征二分图的度量方式
  # spatial_bi_graph_method 用于构建空间距离二分图的度量方式
  # SRIBG 融合二分图
  
  watch$start()
  message("preprocess")
  n <- ncol(mat) # 样本数量
  if(cluster_feature == "pca") {
    sc <- CreateSeuratObject(counts = mat)
    sc <- NormalizeData(sc,verbose = FALSE)
    sc <- FindVariableFeatures(sc,verbose = FALSE)
    sc <- ScaleData(sc,verbose = FALSE)
    sc <- RunPCA(sc,verbose = FALSE)
    pca <- Embeddings(sc, reduction = "pca")
    features_df <- pca[,1:pca_num]
    # message("PCA")
    # pca <- princomp(x = t(LayerData(sc,layer = "scale.data")),cor = TRUE)
    # features_df <- pca$scores[,1:pca_num]
  } else if(cluster_feature == "spatial_related_gene") {
    mat <- log1p(1e4*t(t(mat)/colSums(mat))) # 归一化
    expr_cell_num <- rowSums(mat > 0) # 每个基因表达的基因数
    # gene_var <- rowMeans((mat - rowMeans(mat))^2) # 每个基因的方差
    genes_id <- which(expr_cell_num > 10) #  & gene_var > 0.1
    # moran_w <- moran1_weight_matrix(coordinate = coordinate, min_dist = 139) # 空间权重矩阵
    moran_w <- moran1_weight_matrix(coordinate = coordinate, knn = spatial_weight_knn) # 空间权重矩阵
    genes_moran <- multi_moran1(W = moran_w, feature_matrix = mat[genes_id,] |> t(), batch = 2000)
    genes <- names(genes_moran)[genes_moran > moran_threshold]
    message("selected genes number: ",length(genes))
    features_df <- mat[match(genes,rownames(mat)),] |> t() |> as.matrix()
  }
  
  # 空间临近平均-----
  # nnmeans: nearest neighber means
  if(nnmeans == TRUE) {
    # spatial_dist_mat <- dist(features_df) |> as.matrix()
    # nnid <- apply(spatial_dist_mat, MARGIN = 1, function(x) {
    #   return(order(x)[1:knnmeans]) # 取距离最近的knnmeans个样本的id
    # })
    # nnid <- rbind(1:n,nnid)
    # nnid <- nnid |> as.integer()
    # features_df <- rowsum(features_df[nnid,],rep(1:n, each = (knnmeans+1)))/(knnmeans+1)
    features_df <- spatial_nn_mean(
      cell_features = features_df,
      coord = coordinate,
      radius = 139
    )
  }
  
  # 选择锚点-----
  message("select anchors")
  if(anchor_feature == "Expr") {
    anchor_feature_mat <- features_df
  } else if(anchor_feature == "coord") {
    anchor_feature_mat <- coordinate
  }
  if(anchor_method %in% c("BKHK", "BKHK_density")) {
    anchor_results <- hKM(X = t(anchor_feature_mat), k = anchor_layers, seed = seed) # 平衡层次k-means聚类，分为均匀的2^k个簇
    anchors <- select_anchor(
      X = t(anchor_feature_mat), y = anchor_results$y, centres = anchor_results$centres
    ) # 选择与各聚类中心最近的样本为锚点
    if(anchor_method == "BKHK_density") {
      anchors <- replace_anchors_by_density(X = t(features_df), anchors = anchors)
    }
  } else if(anchor_method == "DPC") {
    # DPC: density peak cluster
    feature_dist <- dist(anchor_feature_mat)
    feature_clust <- densityClust::densityClust(feature_dist, gaussian=TRUE)
    anchors <- which(
      (feature_clust$delta > quantile(feature_clust$delta,0.8)) &
        (feature_clust$rho > quantile(feature_clust$rho,0.2))
    )
  }
  
  anchor_matrix <- features_df[anchors,] |> t() # 锚点数据
  sample_matrix <- features_df[setdiff(1:n,anchors),] |> t() # 样本数据
  # anchors |> head() |> print()
  
  # 二分图矩阵，亲和度-----
  # 锚点与其它样本之间的标签矩阵
  # bgm: bipartite graph matrix
  message("bipartite graph")
  bgm <- construct_bipartite_graph(
    sample.matrix = sample_matrix,
    anchor.matrix = anchor_matrix,
    quantile_anchor = anchor_quantile,
    k = anchor_knn, # 最邻近锚点数量
    method = expr_bi_graph_method
  )
  
  # 融合二分图-----
  # SRIBG: spatial_RNA_integrated_bipartite_graph
  if(SRIBG == TRUE) {
    sample_spatial_matrix <- coordinate[setdiff(1:n,anchors),] |> t() # 样本数据
    anchor_spatial_matrix <- coordinate[anchors,] |> t() # 锚点数据
    # bgm: spatial bipartite graph matrix
    sbgm <- construct_bipartite_graph(
      sample.matrix = sample_spatial_matrix,
      anchor.matrix = anchor_spatial_matrix,
      quantile_anchor = anchor_quantile,
      k = anchor_knn, # 最邻近锚点数量
      method = "euclidean"
    )
    bgm <- (wbg*bgm + (1-wbg)*sbgm)/2 # wbg: weight bipartite_graph
  }
  
  # 标签矩阵-----
  # 随机初始化锚点的标签
  # if(!is.null(seed)) set.seed(seed)
  anchor_labels <- sample(
    x = 1:n.clusters,
    size = length(anchors),
    replace = TRUE
  ) |> factor()
  label_matrix <- model.matrix(~ anchor_labels - 1)
  # labels |> head() |> print()
  
  message("optimze")
  RES <- FCAG(bgm, label_matrix)
  
  # 聚类结果-----
  pred <- rep(NA, n)
  pred[setdiff(1:n,anchors)] <- RES$y # unique(true.label)[RES$y]
  pred[anchors] <- RES$label # unique(true.label)[RES$label]
  
  
  # refine label-----
  ## 选择用于refine的特征-----
  if(!is.null(feature_refine)) {
    if(feature_refine == "coordinate") {
      feature_refine_mat <- coordinate
    } else if(feature_refine == "coordinate_pca") {
      feature_refine_mat <- cbind(coordinate, features_df)
    }
    ## 选择refine的方法-----
    if(refine_label == "knn") {
      pred <- refine_label_knn(
        mat = feature_refine_mat,
        label = pred,
        radius = 30
      )
    } else if(refine_label == "svm") {
      pred <- refine_label_svm(features = feature_refine_mat, label = pred)
    }
  }
  
  # RES$pred <- as.factor(pred)
  RES$pred <- factor(pred,levels = paste0(1:length(unique(pred))),ordered = TRUE)
  RES$anchor_id <- anchors
  # RES$gene_moran <- genes_moran
  
  elapsed <- watch$stop()
  message("elapsed: ",elapsed)
  RES$elapsed <- elapsed
  
  return(RES)
}

stFCAG2 <- function(st.data, spatial.coordinate, n.clusters, m, k, refine.label = TRUE, seed = NULL) {
  # Data d × n matrix，d dim,n sample
  # n.clusters 类数目
  # m 锚点数量2^m
  # k 最邻近锚点数量
  
  n <- ncol(st.data) # 样本数量
  
  # 筛选锚点-----
  anchor_results <- hKM(X = spatial.coordinate, k = m, seed = seed) # 平衡层次k-means聚类，分为均匀的2^k个簇
  anchors <- select_anchor(
    X = spatial.coordinate, y = anchor_results$y, centres = anchor_results$centres
  ) # 选择与各聚类中心最近的样本为锚点
  anchor_matrix <- st.data[,anchors] # 锚点数据
  sample_matrix <- st.data[,setdiff(1:n,anchors)] # 样本数据
  
  # 相似矩阵，二分图-----
  bgm <- construct_bipartite_graph(
    sample.matrix = sample_matrix,
    anchor.matrix = anchor_matrix,
    k = k # 最邻近锚点数量
  )
  
  # 标签矩阵-----
  if(!is.null(seed)) set.seed(seed)
  labels <- sample(
    x = 1:n.clusters,
    size = length(anchors),
    replace = TRUE
  ) |> factor()
  label_matrix <- model.matrix(~ labels - 1)
  
  RES <- FCAG(bgm, label_matrix)
  
  # 聚类结果-----
  pred <- rep(NA, n)
  pred[setdiff(1:n,anchors)] <- RES$y # unique(true.label)[RES$y]
  pred[anchors] <- RES$label # unique(true.label)[RES$label]
  
  if(refine.label == TRUE) {
    pred <- refine_label(mat = t(st.data),label = pred)
  }
  
  RES$pred <- as.factor(pred)
  RES$anchor_id <- anchors
  
  return(RES)
}
