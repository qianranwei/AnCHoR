library(Seurat)

datadir <- "E:/Data/stRNA/DLPFC/"
slice <- list.files(datadir)
s <- slice[1]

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
  st <- NormalizeData(st) |>
    FindVariableFeatures() |>
    ScaleData() |>
    RunPCA() |>
    RunUMAP(dims = 1:25) |>
    FindNeighbors(dims = 1:25)
  cluster_num_diff <- integer()
  for (res in seq(0.1, 1.2, 0.1)) {
    st <- FindClusters(
      object = st,
      resolution = res,
      algorithm = 4,
      random.seed = 123
    )
    pred_cluster_num <- st@meta.data[[paste0("Spatial_snn_res.", res)]] |>
      unique() |>
      length()
    cluster_num_diff[[paste0("res", res)]] <- abs(
      pred_cluster_num - length(unique(st$layer_guess))
    )
  }
  res <- seq(0.1, 1.2, 0.1)[which.min(cluster_num_diff)]
  label_list[[s]] <- st@meta.data[[paste0("Spatial_snn_res.", res)]]
  names(label_list[[s]]) <- rownames(st@meta.data)
}
saveRDS(label_list, "results/spatial_compare/Leiden/label_list.rds")
