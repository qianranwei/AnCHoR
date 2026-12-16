dataname <- list.dirs(
  "results/spatial_compare/BayesSpace/",
  recursive = FALSE
) |>
  basename()

barcode_list <- list()
for (s in dataname) {
  metadata <- read.table(paste0("E:/Data/stRNA/DLPFC/", s, "/metadata.tsv"))
  barcode_list[[s]] <- metadata$barcode
}
sapply(barcode_list, length)


# BayesSpace-----
label_list <- list()
for (s in dataname) {
  metadata <- read.table(
    paste0("results/spatial_compare/BayesSpace/", s, "/metadata.tsv"),
    header = TRUE,
    sep = "\t"
  )
  barcodes <- barcode_list[[s]]
  label_vector <- rep(NA, length(barcodes))
  names(label_vector) <- barcodes
  label_vector[match(
    rownames(metadata),
    names(label_vector)
  )] <- metadata$spatial.cluster
  label_list[[s]] <- label_vector
}
sapply(label_list, length)
saveRDS(label_list, "results/spatial_compare/BayesSpace/label_list.rds")

# SpaGCN-----
label_list <- list()
for (s in dataname) {
  metadata <- read.table(
    paste0("results/spatial_compare/SpaGCN/", s, "/metadata.tsv"),
    header = TRUE,
    sep = "\t"
  )
  barcodes <- barcode_list[[s]]
  label_vector <- rep(NA, length(barcodes))
  names(label_vector) <- barcodes
  label_vector[match(
    metadata$barcode,
    names(label_vector)
  )] <- metadata$SpaGCN
  label_list[[s]] <- label_vector
}
sapply(label_list, length)
saveRDS(label_list, "results/spatial_compare/SpaGCN/label_list.rds")

# STAGATE-----
label_list <- list()
for (s in dataname) {
  spot_labels <- read.table(
    paste0("results/spatial_compare/STAGATE/", s, "_cluster.csv"),
    header = TRUE,
    sep = ","
  )
  barcodes <- barcode_list[[s]]
  label_vector <- rep(NA, length(barcodes))
  names(label_vector) <- barcodes
  label_vector[match(
    spot_labels$barcode,
    names(label_vector)
  )] <- spot_labels$cluster
  label_list[[s]] <- label_vector
}
sapply(label_list, length)
saveRDS(label_list, "results/spatial_compare/STAGATE/label_list.rds")

# stLearn-----
label_list <- list()
for (s in dataname) {
  spot_labels <- read.table(
    paste0("results/spatial_compare/stLearn-output/", s, "/metadata.tsv"),
    header = TRUE,
    sep = "\t"
  )
  spot_labels_vector <- spot_labels$X_pca_kmeans
  label_list[[s]] <- spot_labels_vector
}
sapply(label_list, length)
saveRDS(label_list, "results/spatial_compare/stLearn-output/label_list.rds")

# STMIGCL-----
label_list <- list()
for (s in dataname) {
  spot_labels <- read.table(
    paste0("results/spatial_compare/STMIGCL/", s, ".csv"),
    header = TRUE,
    sep = ","
  )

  barcodes <- barcode_list[[s]]
  label_vector <- rep(NA, length(barcodes))
  names(label_vector) <- barcodes
  label_vector[match(
    spot_labels$spot,
    names(label_vector)
  )] <- spot_labels$pred
  label_list[[s]] <- label_vector
}
sapply(label_list, length)
saveRDS(label_list, "results/spatial_compare/STMIGCL/label_list.rds")

#
method_names <- list.dirs("results/spatial_compare/", recursive = FALSE) |>
  basename()
m <- method_names[1]

for (s in dataname) {
  data_label <- data.frame()
}
for (m in method_names) {
  label_list <- readRDS(paste0("results/spatial_compare/", m))
}

# Truth-----
label_list <- list()
st_list <- readRDS("results/spatial_compare/st_list.rds")
for (s in slice) {
  st <- st_list[[s]]
  label_list[[s]] <- st$layer_guess
}
dir.create("results/spatial_compare/truth/")
saveRDS(label_list, "results/spatial_compare/truth/label_list.rds")


# 合并-----
dataname <- list.dirs(
  "results/spatial_compare/BayesSpace/",
  recursive = FALSE
) |>
  basename()
algorithm <- c(
  "BayesSpace",
  "cfcag",
  "Leiden",
  "Louvain",
  "SpaGCN",
  "STAGATE",
  "stLearn",
  "STMIGCL",
  "truth"
)
label_list <- list()
for (a in algorithm) {
  label_list[[a]] <- readRDS(paste0(
    "results/spatial_compare/",
    a,
    "/label_list.rds"
  ))
}
data_label_list <- list()
for (dn in dataname) {
  for (a in algorithm) {
    data_label_list[[dn]][[a]] <- label_list[[a]][[dn]]
  }
}

for (dn in dataname) {
  sapply(data_label_list[[dn]], length) |> print()
} # 验证细胞数量是否一致

for (dn in dataname) {
  data_label_list[[dn]] |>
    as.data.frame() |>
    write.csv(
      paste0("results/spatial_compare/method_results/s", dn, "_labels.csv"),
      quote = FALSE,
      row.names = FALSE
    )
}


# 去除NA
slice_labels <- read.table(
  paste0("results/spatial_compare/method_results/s", dn, "_labels.csv"),
  sep = ",",
  header = TRUE
)

slice_labels$cfcag |> unique()
slice_labels$cfcag[is.na(slice_labels$cfcag)] <- 1

write.csv(
  slice_labels,
  paste0("results/spatial_compare/method_results/s", dn, "_labels.csv"),
  quote = FALSE,
  row.names = FALSE
)
