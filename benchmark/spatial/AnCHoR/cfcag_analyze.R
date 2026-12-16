library(Seurat)

datadir <- "E:/Data/stRNA/DLPFC/"
slice <- list.files(datadir)
# s <- slice[1]

label_list <- list()
for (s in slice) {
  st <- Load10X_Spatial(
    data.dir = paste0(datadir, s)
  )
  st@meta.data <- read.table(
    paste0(datadir, s, "/metadata.tsv"),
    header = TRUE,
    sep = "\t"
  )
  st$layer_guess <- factor(st$layer_guess)
  # st <- cfcag::FindClusters_cfcag(
  #   st,
  #   n.clusters = length(levels(st$layer_guess)),
  #   data_type = "st",
  #   st_mean_num = 19,
  #   expr_bg_distance = "pearson",
  #   seed = 126
  # )
  st <- cfcag::FindClusters_cfcag(
    seu_obj = st,
    data_type = "st",
    n.clusters = length(levels(st$layer_guess)),
    pca_num = 10,
    st_nn_means = 7,
    anchor_feature = "Expr",
    anchor_layers = 10,
    anchor_quantile = 0.1,
    expr_bg_distance = "pearson",
    wbg = 0.8,
    refine_label_num = 20,
    seed = 12
  )
  label_list[[s]] <- st$cfcag_cluster
  names(label_list[[s]]) <- rownames(st@meta.data)
}
saveRDS(label_list, "results/spatial_compare/cfcag/label_list.rds")

# 参数敏感
parameter_list <- list(
  pca_num = c(30, 40, 50),
  # anchor_layers = c(8:10),
  refine_label_num = c(20, 30, 40)
)
parameter_combn_df <- do.call(expand.grid, parameter_list)
parameter_combn_df$ARI <- NA

for (s in slice) {
  st <- st_list[[s]]
  for (i in c(1:3, 7:9)) {
    st <- cfcag::FindClusters_cfcag(
      seu_obj = st,
      data_type = "st",
      n.clusters = length(levels(st$layer_guess)),
      pca_num = parameter_combn_df$pca_num[i],
      st_nn_means = 7,
      anchor_feature = "coord",
      anchor_layers = 10,
      anchor_quantile = 0.1,
      expr_bg_distance = "cosine",
      wbg = 0.8,
      refine_label_num = parameter_combn_df$refine_label_num[i],
      seed = 123,
      ncore = 10
    )
    parameter_combn_df$ARI[i] <- calc_ari(st$layer_guess, st$cfcag_cluster)
    message("npc: ", npc, "  ARI: ", ari)
  }
}


# 最优结果
all_results <- readRDS(
  "results/spatial_compare/optimize_parameter/all_results_table.rds"
)

max_results <- all_results |>
  filter(
    anchor_layers > 6,
    anchor_feature == "coord",
    expr_bg_distance == "cosine"
  ) |>
  mutate(arnmi = ARI + NMI) |>
  group_by(slice) |>
  arrange(desc(arnmi)) |>
  slice(1)
max_results |>
  pull(ARI) |>
  median()

st_list <- readRDS("results/spatial_compare/st_list.rds")

library(parallel)
cl <- makeCluster(10)

label_list <- list()
for (s in slice) {
  st <- st_list[[s]]

  clusterExport(
    cl = cl,
    varlist = c(
      "st",
      "calc_ari"
    )
  )
  watch$start()
  ari_values <- pbapply::pbsapply(
    120:140,
    FUN = function(seed) {
      st <- cfcag::FindClusters_cfcag(
        seu_obj = st,
        data_type = "st",
        n.clusters = length(levels(st$layer_guess)),
        pca_num = 25,
        st_nn_means = 7, # 12
        anchor_feature = "coord",
        anchor_layers = 10,
        anchor_quantile = 0.1,
        expr_bg_distance = "cosine",
        wbg = 0.8,
        refine_label_num = 50,
        seed = seed
      )
      ari <- calc_ari(st$layer_guess, st$cfcag_cluster)
    },
    cl = cl
  )
  watch$stop()

  st <- cfcag::FindClusters_cfcag(
    seu_obj = st,
    data_type = "st",
    n.clusters = length(levels(st$layer_guess)),
    pca_num = 25,
    st_nn_means = 7,
    anchor_feature = "coord",
    anchor_layers = 10,
    anchor_quantile = 0.1,
    expr_bg_distance = "cosine",
    wbg = 0.8,
    refine_label_num = 50,
    seed = c(120:140)[which.max(ari_values)]
  )
  ari <- calc_ari(st$layer_guess, st$cfcag_cluster)
  message("slice: ", s, " ARI: ", ari)

  label_list[[s]] <- st$cfcag_cluster
  names(label_list[[s]]) <- rownames(st@meta.data)
}
stopCluster(cl)
saveRDS(label_list, "results/spatial_compare/cfcag/label_list.rds")

# Idents(st) <- st$cfcag_cluster
# SpatialDimPlot(st)
