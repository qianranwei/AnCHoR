library(Seurat,verbose = FALSE)
library(cidr)
source("/data/coding/functions/time.R")
source("/data/coding/functions/utils.R")

args <- commandArgs(trailingOnly = TRUE)
dataname <- args[1]

# example(cidr)
directory <- "/data/coding/DATASETS"
# dataset <- list.files(directory)
# results <- data.frame(
#   data = character(0),
#   method = character(0),
#   ari = numeric(0),
#   nmi = numeric(0),
#   pur = numeric(0),
#   hs = numeric(0),
#   elapsed = numeric(0)
# ) # 数据，方法，参数，指标，耗时


message(dataname)
sc <- readRDS(file.path(directory,dataname,"seurat_obj_with_scimpute.rds"))
DefaultAssay(sc) <- "RNA"

true.label <- sc$true_labels
if(!is.factor(true.label)) true.label <- as.factor(true.label) # 将标签转为因子类型
ncluster <- length(levels(true.label))
# ncol(sc)

watch$start() # 起始时间
# 2. 创建CIDR对象
cidr <- scDataConstructor(as.matrix(LayerData(sc,assay = "RNA",layer = "counts")))
rm(sc)

# 3. 确定检测阈值
cidr <- determineDropoutCandidates(cidr)

# 4. 计算细胞间距离矩阵
cidr <- wThreshold(cidr)
cidr <- scDissim(cidr)

# 5. 降维(PCoA)
cidr <- scPCA(cidr)

# 6. 聚类
cidr <- nPC(cidr) # 确定主坐标数
cidr <- scCluster(cidr)

elapsed <- watch$stop()

saveRDS(cidr@clusters,paste0("/data/coding/results/CIDR/",dataname,"_label.rds"))

# metric_res <- evalution_metric(true.label, cidr@clusters)
new_row <- data.frame(
data = dataname,
method = "CIDR",
# ari = metric_res$ari_value, nmi = metric_res$nmi_value,
# pur = metric_res$pur, hs = metric_res$hs,
elapsed = elapsed
)
write.table(
    x = new_row,
    file = "/data/coding/results/CIDR/metrics.csv",
    row.names = FALSE, col.names = FALSE,
    append = TRUE
)
# results <- rbind.data.frame(results, new_row)

# writexl::write_xlsx(results,path = "results/compare/CIDR/metrics.xlsx")


