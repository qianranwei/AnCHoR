library(Seurat)
source("functions/metrics.R")

datadir <- "E:/Data/stRNA/DLPFC/"
slice <- list.files(datadir)

method_names <- c(
  "BayesSpace",
  "cfcag",
  "Leiden",
  "Louvain",
  "SpaGCN",
  "STAGATE",
  "stLearn",
  "STMIGCL"
)
metrics <- c("ARI", "NMI", "AMI", "Accuracy", "Purity")
metrics_array <- array(
  dim = c(12, 8, 5),
  dimnames = list(slice, method_names, metrics)
)

# s <- slice[1]
# m <- method_names[1]
for (s in slice) {
  st <- Load10X_Spatial(
    data.dir = paste0(datadir, s)
  )
  meta.data <- read.table(
    paste0("results/spatial_compare/method_results/s", s, "_labels.csv"),
    header = TRUE,
    sep = ","
  )
  # rownames(meta.data) <- colnames(st)
  # names(meta.data)[7] <- "stLearn"

  # meta.data.origin <- read.table(
  #   paste0("E:/Data/stRNA/DLPFC/", s, "/metadata.tsv"),
  #   header = TRUE,
  #   sep = "\t"
  # )
  # meta.data <- cbind.data.frame(
  #   meta.data,
  #   groungd_truth = meta.data.origin[["layer_guess"]]
  # )
  # meta.data <- meta.data[, c(9, 2:4, 1, 5:8)]
  for (m in method_names) {
    metrics_array[s, m, "ARI"] <- calc_ari(
      meta.data$truth,
      meta.data[[m]]
    )
    metrics_array[s, m, "NMI"] <- calc_nmi(
      meta.data$truth,
      meta.data[[m]]
    )
    metrics_array[s, m, "AMI"] <- calc_ami(
      meta.data$truth,
      meta.data[[m]]
    )
    metrics_array[s, m, "Accuracy"] <- calc_accuracy(
      meta.data$truth,
      meta.data[[m]]
    )
    metrics_array[s, m, "Purity"] <- calc_purity(
      meta.data$truth,
      meta.data[[m]]
    )
  }
}
saveRDS(metrics_array, "results/spatial_compare/metrics.rds")
