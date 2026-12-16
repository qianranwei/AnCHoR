library(Seurat)


directory <- "DATASETS"
dataset <- list.dirs(directory,recursive = FALSE) |> basename()
data_num <- length(dataset)

results <- data.frame(
  data = character(0),
  npc = numeric(0),
  res = numeric(0),
  ari = numeric(0),
  nmi = numeric(0),
  pur = numeric(0),
  hs = numeric(0),
  elapsed = integer(0)
) # 指标，参数，耗时

for(dataname in dataset) {
  watch$start() # 起始时间
  
  message(dataname)
  sc <- readRDS(file.path(directory,dataname,"seurat_obj_with_scimpute.rds"))
  DefaultAssay(sc) <- "RNA"
  sc <- NormalizeData(sc,verbose = FALSE) |>
    FindVariableFeatures(verbose = FALSE) |>
    ScaleData(verbose = FALSE) |>
    RunPCA(verbose = FALSE) |>
    FindNeighbors(dims = 1:25,reduction = "pca",verbose = FALSE) |>
    FindClusters(verbose = FALSE)
  saveRDS(sc$seurat_clusters,paste0("results/compare/Seurat/",dataname,"_labele.rds"))
  
  metric_res <- evalution_metric(sc$true_labels, sc$seurat_clusters)
  new_row <- data.frame(
    data = dataname,
    npc = 25,
    res = 0.8,
    ari = metric_res$ari_value,
    nmi = metric_res$nmi_value,
    pur = metric_res$pur,
    hs = metric_res$hs,
    elapsed = watch$stop()
  ) # 指标，参数，耗时
  results <- rbind.data.frame(results,new_row)
}
writexl::write_xlsx(results,path = "results/compare/Seurat/metrics.xlsx")
