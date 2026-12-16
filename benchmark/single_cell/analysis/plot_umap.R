library(Seurat)
library(ggplot2)
library(patchwork)

# metrics_array <- readRDS("results/compare/metrics.rds")
dataname <- list.dirs("DATASETS/", recursive = FALSE) |> basename()
# color10 <- paletteer::palettes_d$ggthemes$Tableau_10
color20 <- paletteer::palettes_d$ggthemes$Tableau_20
color20 <- color20[c(1:10 * 2 - 1, 1:10 * 2)]
# colorspace::swatchplot(color20)

algorithm <- c(
  "Truth",
  "AnCHoR",
  "CIDR",
  "dropClust",
  "GiniClust3",
  "MAGIC",
  "SAVER",
  "SC3",
  "scImpute",
  "scSHC",
  "scSimGCL",
  "Seurat",
  "CHOIR"
)
# 计算轮廓系数
sil_mat <- matrix(
  nrow = length(dataname),
  ncol = length(algorithm),
  dimnames = list(dataname, algorithm)
)
for (dn in dataname) {
  sc <- readRDS(file.path(
    "DATASETS",
    dn,
    "seurat_obj_with_scimpute.rds"
  ))
  meta.data <- read.table(
    paste0(
      "results/compare/method_labels/",
      dn,
      "_labels.csv"
    ),
    header = TRUE,
    sep = ","
  )
  sil_mat[dn, ] <- sapply(algorithm, FUN = function(m) {
    sil <- bluster::approxSilhouette(
      FetchData(sc, vars = c("umap_1", "umap_2")),
      meta.data[[m]]
    )
    return(mean(sil$width))
  })
}
saveRDS(sil_mat, "results/compare/sil_mat.rds")
sil_mat <- readRDS("results/compare/sil_mat.rds")

plot_list <- list()
for (dn in dataname) {
  meta.data <- read.table(
    paste0("results/compare/method_labels/", dn, "_labels.csv"),
    header = TRUE,
    sep = ","
  )
  sc <- readRDS(file.path(
    "DATASETS",
    dn,
    "seurat_obj_with_scimpute.rds"
  ))
  DefaultAssay(sc) <- "RNA"
  colnames(sil_mat)[grep("scFCAG", colnames(sil_mat))] <- "AnCHoR"
  names(meta.data)[grep("scFCAG", names(meta.data))] <- "AnCHoR"
  colnames(sil_mat)[grep("truth", colnames(sil_mat))] <- "Truth"
  names(meta.data)[grep("truth", names(meta.data))] <- "Truth"
  # umap_dir <- file.path("results/compare/umap", dn)
  # if (!dir.exists(umap_dir)) {
  #   dir.create(umap_dir)
  # }
  for (m in algorithm) {
    message(dn, " ", m)
    sc@meta.data[[m]] <- meta.data[[m]] |> factor()
    ncluster <- length(unique(meta.data[[m]]))
    if (ncluster <= 20) {
      color <- color20[1:ncluster]
    } else {
      color <- colorRampPalette(color20)(ncluster)
    }
    p <- plot.umap(sc, feature = m, color = color)
    if (m == "Truth") {
      plot_title <- paste0(
        dn,
        " ",
        m,
        "  Silhouette: ",
        round(sil_mat[dn, m], digits = 3)
      )
    } else {
      plot_title <- paste0(
        m,
        "  Silhouette: ",
        round(sil_mat[dn, m], digits = 3)
      )
    }
    plot_list[[dn]][[m]] <- p + ggtitle(plot_title)

    # ggsave(
    #   file.path(umap_dir, paste0(dn, "_", m, "_umap.png")),
    #   p,
    #   width = 5,
    #   height = 5
    # )
    # ggsave(
    #   file.path(umap_dir, paste0(dn, "_", m, "_umap.pdf")),
    #   p,
    #   width = 5,
    #   height = 5
    # )
  }
  # p <- (wrap_elements(plot_list[[dn]][[1]],) /
  #   wrap_plots(plot_list[[dn]][-1], nrow = 3, ncol = 4)) +
  #   plot_layout(heights = c(1, 3))
  p <- ggpubr::ggarrange(plotlist = plot_list[[dn]], nrow = 3, ncol = 5)
  # p <- ggpubr::as_ggplot(p)
  ggsave(
    file.path("results/compare/umap/combn/", paste0(dn, "_umap.pdf")),
    p,
    units = "mm",
    width = 160 * 2.5,
    height = 100 * 2.5,
    bg = "white"
    # scale = 1 / 4
  )
}

# plot_list <- list()
# for (dn in dataname) {
#   meta.data <- read.table(
#     paste0("results/compare/method_labels/", dn, "_labels.csv"),
#     header = TRUE,
#     sep = ","
#   )
#   sc <- readRDS(file.path(
#     "DATASETS",
#     dn,
#     "seurat_obj_with_scimpute.rds"
#   ))
#   DefaultAssay(sc) <- "RNA"
#   sc <- NormalizeData(sc, verbose = FALSE) |>
#     FindVariableFeatures(verbose = FALSE) |>
#     ScaleData(verbose = FALSE) |>
#     RunPCA(verbose = FALSE) |>
#     RunUMAP(reduction = "pca", dims = 1:20)
#   for (m in names(meta.data)) {
#     sc@meta.data[[m]] <- meta.data[[m]] |> factor()
#     plot_list[[paste0(dn, "_", m)]] <- plot_umap(sc, metaname = m)
#   }
# }
# p <- ggpubr::ggarrange(plotlist = plot_list[1:13], ncol = 4, nrow = 4)
# ggsave("results/compare/uamp1.png", plot = p, width = 20, height = 20)

# cowplot 组图-----

# 统计类数目
for (dn in dataname) {
  sc <- readRDS(file.path(
    "DATASETS",
    dn,
    "seurat_obj_with_scimpute.rds"
  ))
  message(dn, ": ", sc$true_labels |> unique() |> length())
}
