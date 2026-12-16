library(Seurat)
library(SingleCellExperiment,verbose = FALSE)
library(SC3)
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
sce <- SingleCellExperiment(
assays = list(
    counts = as.matrix(LayerData(sc,assay = "RNA",layer = "counts")),
    logcounts = as.matrix(LayerData(sc,assay = "RNA",layer = "data"))
),
colData = sc@meta.data
)
# define feature names in feature_symbol column
rowData(sce)$feature_symbol <- rownames(sce)

watch$start() # 起始时间
sce <- sc3(sce, ks = ncluster, biology = FALSE, n_cores = 2)
# sce <- sc3_prepare(sce,n_cores = 1)
# sce <- sc3_calc_dists(sce)
# sce <- sc3_calc_transfs(sce)
# sce <- sc3_kmeans(sce,ks = ncluster)
# sce <- sc3_calc_consens(sce)
# sce <- sc3_run_svm(sce, ks = 2:4) # svm分类剩余细胞！！！
pred.label <- sce[[paste0("sc3_",ncluster,"_clusters")]]
if(sum(is.na(pred.label)) > 0) {
    message("run SVM")
    sce <- sc3_run_svm(sce, ks = ncluster)
}
pred.label <- sce[[paste0("sc3_",ncluster,"_clusters")]]
elapsed <- watch$stop()

saveRDS(pred.label, paste0("/data/coding/results/SC3/",dataname,"_label.rds"))
# metric_res <- evalution_metric(true.label, pred.label)
new_row <- data.frame(
data = dataname,
method = "SC3",
# ncluster = ncluster,
# ari = metric_res$ari_value, nmi = metric_res$nmi_value,
# pur = metric_res$pur, hs = metric_res$hs,
elapsed = elapsed
)
write.table(
    x = new_row,
    file = "/data/coding/results/SC3/metrics.csv",
    row.names = FALSE, col.names = FALSE,
    append = TRUE
)

