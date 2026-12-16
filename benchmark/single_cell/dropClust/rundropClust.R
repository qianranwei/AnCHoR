library(Seurat)
library(SingleCellExperiment,verbose = FALSE)
library(dropClust)
source("/data/coding/functions/time.R")
source("/data/coding/functions/utils.R")

args <- commandArgs(trailingOnly = TRUE)
dataname <- args[1]

directory <- "/data/coding/DATASETS"

message(dataname)
sc <- readRDS(file.path(directory,dataname,"seurat_obj_with_scimpute.rds"))
DefaultAssay(sc) <- "RNA"

true.label <- sc$true_labels
if(!is.factor(true.label)) true.label <- as.factor(true.label) # 将标签转为因子类型
ncluster <- length(levels(true.label))

sc@assays$scimpute <- NULL
# sce <- as.SingleCellExperiment(sc)

# rm(sc)
# create a SingleCellExperiment object
# create a SingleCellExperiment object
  sce <- SingleCellExperiment(
    assays = list(
      counts = as.matrix(LayerData(sc,assay = "RNA",layer = "counts"))
    ),
    colData = sc@meta.data
  )
  rm(sc)
  
  ngenes <- 1e3
  conf <- 0.8
  watch$start() # 起始时间
  # dropClust
  # sce<-FilterCells(sce)
  sce<-FilterGenes(sce)
  sce<-CountNormalize(sce)
  sce<-RankGenes(sce, ngenes_keep = ngenes)
  sce<-Sampling(sce)
  sce<-RankPCAGenes(sce)
  sce<-Cluster(sce, method = "default", conf = conf)
  cluster <- sce$ClusterIDs
  cluster <- as.character(cluster)
  cluster[is.na(cluster)] <- 0
  cluster <- as.factor(cluster)
  elapsed <- watch$stop()

saveRDS(cluster, paste0("/data/coding/results/dropClust/",dataname,"_label.rds"))
# metric_res <- evalution_metric(true.label, pred.label)
new_row <- data.frame(
data = dataname,
method = "dropClust",
# ncluster = ncluster,
# ari = metric_res$ari_value, nmi = metric_res$nmi_value,
# pur = metric_res$pur, hs = metric_res$hs,
elapsed = elapsed
)
write.table(
    x = new_row,
    file = "/data/coding/results/dropClust/metrics.csv",
    row.names = FALSE, col.names = FALSE,
    append = TRUE
)

