# install.packages("E:/myrpackages/cfcag/", repos = NULL, type = "source")
library(Seurat)

directory <- "DATASETS"
dataset <- list.dirs(directory, recursive = FALSE) |> basename()
# s <- slice[1]

label_list <- list()
for (dataname in dataset) {
  message(dataname)
  sc <- readRDS(file.path(
    directory,
    dataname,
    "seurat_obj_with_scimpute.rds"
  ))
  DefaultAssay(sc) <- "RNA"
  ncluster <- length(unique(sc$true_labels))
  sc <- cfcag::FindClusters_cfcag(
    seu_obj = sc,
    n.clusters = ncluster,
    expr_bg_distance = "cosine",
    ncore = 10
  )
  label_list[[dataname]] <- sc$cfcag_cluster
}
saveRDS(label_list, "results/compare/scFCAG/label_list.rds")

# 比较不同距离度量对结果的影响
distance_measure <- c("euclidean", "pearson", "spearman", "cosine")
d <- "euclidean"
dataname <- dataset[6]
label_list <- list()
for (d in distance_measure) {
  for (dataname in dataset) {
    message(d, " ", dataname)
    sc <- readRDS(file.path(
      directory,
      dataname,
      "seurat_obj_with_scimpute.rds"
    ))
    DefaultAssay(sc) <- "RNA"
    ncluster <- length(unique(sc$true_labels))
    sc <- cfcag::FindClusters_cfcag(
      seu_obj = sc,
      n.clusters = ncluster,
      expr_bg_distance = d,
      ncore = 10
    )
    label_list[[d]][[dataname]] <- sc$cfcag_cluster
  }
}
saveRDS(label_list, "results/compare/scFCAG/label_list_distance_measure.rds")

source("functions/metrics.R")
ari_mat <- matrix(nrow = 17, ncol = 3)
dimnames(ari_mat) <- list(dataset, distance_measure[-3])
for (d in distance_measure) {
  for (dataname in dataset) {
    meta.data <- read.table(
      paste0("results/compare/method_labels/", dataname, "_labels.csv"),
      header = TRUE,
      sep = ","
    )
    ari_mat[dataname, d] <- calc_ari(
      meta.data$truth,
      label_list[[d]][[dataname]]
    )
  }
}
ari_mat <- cbind(ari_mat, NA)
colnames(ari_mat)[4] <- "spearman"
saveRDS(ari_mat, "results/compare/scFCAG/distance_measures_ari_mat.rds")
ari_mat[, "cosine"] |> boxplot()

# 最优参数
parameter_combn <- expand.grid(
  seq(10, 50, 10),
  5:10,
  c(0.1, 0.15, 0.2),
  dataset
)
names(parameter_combn) <- c("npc", "nlayer", "quantile", "dataname")
head(parameter_combn)
dim(parameter_combn)

source("functions/metrics.R")
library(parallel)
core_num <- 10
cl <- makeCluster(core_num)
results_list <- list()
watch$start()
for (dn in dataset) {
  sc <- readRDS(file.path(
    directory,
    dn,
    "seurat_obj_with_scimpute.rds"
  ))
  DefaultAssay(sc) <- "RNA"
  ncluster <- length(unique(sc$true_labels))

  data_id <- which(parameter_combn$dataname == dn)
  parameter_combn_sub <- parameter_combn[data_id, ]

  clusterExport(
    cl = cl,
    varlist = c(
      "sc",
      "ncluster",
      "parameter_combn_sub",
      "calc_ari",
      "calc_nmi",
      "calc_ami",
      "calc_accuracy",
      "calc_purity"
    )
  )
  metrics_mat <- pbapply::pbsapply(
    X = 1:nrow(parameter_combn_sub),
    FUN = function(x) {
      sc <- cfcag::FindClusters_cfcag(
        seu_obj = sc,
        n.clusters = ncluster,
        pca_num = parameter_combn_sub$npc[x],
        anchor_layers = parameter_combn_sub$nlayer[x],
        anchor_quantile = parameter_combn_sub$quantile[x],
        expr_bg_distance = "cosine",
        seed = 126
      )
      metrics <- double(5)
      names(metrics) <- c("ari", "nmi", "ami", "accuracy", "purity")
      metrics["ari"] <- calc_ari(sc$true_labels, sc$cfcag_cluster)
      metrics["nmi"] <- calc_nmi(sc$true_labels, sc$cfcag_cluster)
      metrics["ami"] <- calc_ami(sc$true_labels, sc$cfcag_cluster)
      metrics["accuracy"] <- calc_accuracy(sc$true_labels, sc$cfcag_cluster)
      metrics["purity"] <- calc_purity(sc$true_labels, sc$cfcag_cluster)
      return(metrics)
    },
    cl = cl
  )
  dn_results <- cbind.data.frame(
    parameter_combn_sub,
    as.data.frame(t(metrics_mat))
  )
  results_list[[dn]] <- dn_results
}
stopCluster(cl)
watch$stop()

results_table <- do.call(rbind.data.frame, results_list)
write.table(
  results_table,
  "results/compare/scFCAG/parameter_combn_results_table.csv",
  sep = ",",
  quote = FALSE,
  col.names = TRUE,
  row.names = FALSE
)
library(dplyr)
# 按ARI指标排序
results_table_max <- results_table |>
  group_by(dataname) |>
  arrange(desc(nmi), desc(ari)) |>
  slice(1)
# 按ARI指标排序
results_table_max <- results_table |>
  mutate(arnmi = 0.3 * ari + 0.7 * nmi) |>
  group_by(dataname) |>
  arrange(desc(arnmi)) |>
  slice(1)
write.table(
  results_table_max,
  "results/compare/scFCAG/max_parameter_combn_results_table.csv",
  sep = ",",
  quote = FALSE,
  col.names = TRUE,
  row.names = FALSE
)
results_table_max$ari |> boxplot()

label_list <- list()
for (dataname in dataset) {
  message(dataname)
  sc <- readRDS(file.path(
    directory,
    dataname,
    "seurat_obj_with_scimpute.rds"
  ))
  DefaultAssay(sc) <- "RNA"
  ncluster <- length(unique(sc$true_labels))
  i <- which(results_table_max$dataname == dataname)
  sc <- cfcag::FindClusters_cfcag(
    seu_obj = sc,
    n.clusters = ncluster,
    pca_num = results_table_max$npc[i],
    anchor_layers = results_table_max$nlayer[i],
    anchor_quantile = results_table_max$quantile[i],
    seed = results_table_max$seed[i],
    expr_bg_distance = "cosine",
    ncore = 1
  )
  label_list[[dataname]] <- sc$cfcag_cluster
  ari <- calc_ari(sc$true_labels, sc$cfcag_cluster)
  message(dataname, ": ", ari)
}
saveRDS(label_list, "results/compare/scFCAG/label_list.rds")
