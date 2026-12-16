library(Seurat)
source("functions/BKHK.R")
source("functions/FCAG.R")
source("functions/refine.R")
source("functions/main.R")
source("functions/utils.R")
source("functions/time.R")

directory <- "DATASETS"
dataset <- list.dirs(directory, recursive = FALSE) |> basename()

results <- data.frame(
  data = character(0),
  npc = numeric(0),
  nc = numeric(0), # number cluster
  anchor_num = integer(0), # number anchor
  neighbor_anchor_quantile = numeric(0), # number neighbor anchor
  ari = numeric(0),
  nmi = numeric(0),
  pur = numeric(0),
  hs = numeric(0),
  elapsed = integer(0)
) # 指标，参数，耗时

for (dataname in dataset) {
  message(dataname)
  sc <- readRDS(file.path(directory, dataname, "seurat_obj_with_scimpute.rds"))
  DefaultAssay(sc) <- "RNA"
  ncluster <- length(unique(sc$true_labels))
  anchor_level <- get_anchor_level(ncol(sc))

  watch$start() # 起始时间
  sc1_fcag_results <- scFCAG(
    Data = Embeddings(sc)[, 1:30] |> t(),
    n.clusters = ncluster,
    anchor_num = anchor_level,
    neighbor_anchor_quantile = 0.2,
    distance_method = "euclidean",
    # m = 9,
    # k = 30,
    seed = 9
  )
  saveRDS(
    sc1_fcag_results$pred,
    paste0("results/compare/scFCAG/", dataname, "_label.rds")
  )

  metric_res <- evalution_metric(sc$true_labels, sc1_fcag_results$pred)
  new_row <- data.frame(
    data = dataname,
    npc = 30,
    nc = ncluster,
    anchor_num = 2^anchor_level,
    neighbor_anchor_quantile = 0.2,
    ari = metric_res$ari_value,
    nmi = metric_res$nmi_value,
    pur = metric_res$pur,
    hs = metric_res$hs,
    elapsed = watch$stop()
  ) # 指标，参数，耗时
  results <- rbind.data.frame(results, new_row)
}
writexl::write_xlsx(results, path = "results/compare/scFCAG/metrics.xlsx")
