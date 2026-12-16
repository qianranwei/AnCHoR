library(Seurat,verbose = FALSE)
library(scSHC)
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
# ncol(sc)

watch$start() # 起始时间
scm <- LayerData(sc,assay = "RNA",layer = "counts")
clusters <- scSHC(data = scm,cores = 2)
elapsed <- watch$stop()

saveRDS(clusters,paste0("/data/coding/results/scSHC/",dataname,"_label.rds"))

# metric_res <- evalution_metric(true.label, cidr@clusters)
new_row <- data.frame(
data = dataname,
method = "scSHC",
# ari = metric_res$ari_value, nmi = metric_res$nmi_value,
# pur = metric_res$pur, hs = metric_res$hs,
elapsed = elapsed
)
write.table(
    x = new_row,
    file = "/data/coding/results/scSHC/metrics.csv",
    row.names = FALSE, col.names = FALSE,
    append = TRUE
)


