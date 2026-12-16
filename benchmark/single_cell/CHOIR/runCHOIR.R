library(Seurat)
library(CHOIR)
source("/data/coding/functions/time.R")
source("/data/coding/functions/utils.R")

args <- commandArgs(trailingOnly = TRUE)
dataname <- args[1]

directory <- "/data/coding/DATASETS"

message(dataname)
sc <- readRDS(file.path(directory,dataname,"seurat_obj_with_scimpute.rds"))
DefaultAssay(sc) <- "RNA"

watch$start() # 起始时间
sc <- CHOIR(object = sc,n_cores = 1)
elapsed <- watch$stop()

pred <- sc@meta.data[,grep("CHOIR",names(sc@meta.data))]
saveRDS(pred, paste0("/data/coding/results/CHOIR/",dataname,"_label.rds"))

new_row <- data.frame(
data = dataname,
method = "CHOIR",
elapsed = elapsed
)
write.table(
    x = new_row,
    file = "/data/coding/results/CHOIR/metrics.csv",
    row.names = FALSE, col.names = FALSE,
    append = TRUE
)
