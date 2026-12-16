dataname <- list.dirs("DATASETS/", recursive = FALSE) |> basename()

# CHOIR-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/CHOIR/", dn, "_label.rds")
  if (file.exists(path)) {
    l[[dn]] <- readRDS(path) |> factor(ordered = TRUE)
  }
  message(dn, " ", l[[dn]] |> length())
}
saveRDS(l, "results/compare/CHOIR/label_list.rds")

# CIDR-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/CIDR/", dn, "_label.rds")
  if (file.exists(path)) {
    label <- readRDS(path)
    l[[dn]] <- label
    # l[[dn]] <- factor(label, levels = sort(unique(label)), ordered = TRUE)
  }
  message(dn, " ", l[[dn]] |> length())
}
saveRDS(l, "results/compare/CIDR/label_list.rds")
# 缺少Bach的结果！！！

# dropClust-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/dropClust/", dn, "_label.rds")
  if (file.exists(path)) {
    label <- readRDS(path)
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> levels() |> as.numeric() |> sort(),
      ordered = TRUE
    )
  }
  message(dn, " ", l[[dn]] |> length())
}
saveRDS(l, "results/compare/dropClust/label_list.rds")

# GiniClust3-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/GiniClust3/", dn, "_GiniClust3_pred.csv")
  if (file.exists(path)) {
    label <- read.table(path)
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label[[1]],
      levels = label[[1]] |> unique() |> as.numeric() |> sort(),
      ordered = TRUE
    )
    message(dn, " ", l[[dn]] |> length())
  }
}
saveRDS(l, "results/compare/GiniClust3/label_list.rds")

# MAGIC-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/MAGIC/", dn, "_clustering_label.csv")
  if (file.exists(path)) {
    label <- read.table(path, header = TRUE, sep = ",")
    label <- label$cluster_labels
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> unique() |> as.numeric() |> sort(),
      ordered = TRUE
    )
    message(dn, " ", l[[dn]] |> length())
  }
}
saveRDS(l, "results/compare/MAGIC/label_list.rds")

# SAVER-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/SAVER/", dn, "_clustering_label.csv")
  if (file.exists(path)) {
    label <- read.table(path, header = TRUE, sep = ",")
    label <- label$cluster_labels
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> unique() |> as.numeric() |> sort(),
      ordered = TRUE
    )
    message(dn, " ", l[[dn]] |> length())
  }
}
saveRDS(l, "results/compare/SAVER/label_list.rds")

# SC3-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/SC3/", dn, "_label.rds")
  if (file.exists(path)) {
    label <- readRDS(path)
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> levels() |> as.numeric() |> sort(),
      ordered = TRUE
    )
  }
  message(dn, " ", l[[dn]] |> length())
}
saveRDS(l, "results/compare/SC3/label_list.rds")

# scImpute-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/scImpute/", dn, "_label.rds")
  if (file.exists(path)) {
    label <- readRDS(path)
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> levels() |> as.numeric() |> sort(),
      ordered = TRUE
    )
    message(dn, " ", l[[dn]] |> length())
  }
}
saveRDS(l, "results/compare/scImpute/label_list.rds")

# scSimGCL-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/scSimGCL/", dn, "_all_labels.csv")
  if (file.exists(path)) {
    label <- read.table(path, header = TRUE, sep = ",")
    label <- label$Cluster_Label |> factor()
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> levels() |> as.numeric() |> sort(),
      ordered = TRUE
    )
    message(dn, " ", l[[dn]] |> length())
  }
}
saveRDS(l, "results/compare/scSimGCL/label_list.rds")

# scSHC-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/scSHC/", dn, "_label.rds")
  if (file.exists(path)) {
    label <- readRDS(path)
    label <- label[[1]]
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> unique() |> sort(),
      ordered = TRUE
    )
    message(dn, " ", l[[dn]] |> length())
  }
}
saveRDS(l, "results/compare/scSHC/label_list.rds")


# Seurat-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/Seurat/", dn, "_labele.rds")
  if (file.exists(path)) {
    label <- readRDS(path)
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> levels() |> as.numeric() |> sort(),
      ordered = TRUE
    )
    message(dn, " ", l[[dn]] |> length())
  }
}
saveRDS(l, "results/compare/Seurat/label_list.rds")

# cfcag-----
l <- list()
for (dn in dataname) {
  path <- paste0("results/compare/scFCAG/", dn, "_label.rds")
  if (file.exists(path)) {
    label <- readRDS(path)
    # l[[dn]] <- label
    l[[dn]] <- factor(
      label,
      levels = label |> levels() |> as.numeric() |> sort(),
      ordered = TRUE
    )
    message(dn, " ", l[[dn]] |> length())
  }
}
saveRDS(l, "results/compare/scFCAG/label_list.rds")

# truth-----
l <- list()
for (dn in dataname) {
  sc <- readRDS(file.path(
    "DATASETS",
    dn,
    "seurat_obj_with_scimpute.rds"
  ))
  label <- sc$true_labels |> factor()
  l[[dn]] <- factor(
    label,
    levels = label |> levels() |> as.numeric() |> sort(),
    ordered = TRUE
  )
  message(dn, " ", l[[dn]] |> length())
}
saveRDS(l, "results/compare/truth/label_list.rds")


# 合并-----
dataname <- list.dirs("DATASETS/", recursive = FALSE) |> basename()
# algorithm <- list.dirs("results/compare/", recursive = FALSE) |> basename()
# algorithm <- algorithm[-6]
algorithm <- c(
  "CHOIR",
  "CIDR",
  "dropClust",
  "GiniClust3",
  "MAGIC",
  "SAVER",
  "SC3",
  "scFCAG",
  "scImpute",
  "scSHC",
  "scSimGCL",
  "Seurat",
  "truth"
)
label_list <- list()
for (a in algorithm) {
  label_list[[a]] <- readRDS(paste0("results/compare/", a, "/label_list.rds"))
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
      paste0("results/compare/method_labels/", dn, "_labels.csv"),
      quote = FALSE,
      row.names = FALSE
    )
}
