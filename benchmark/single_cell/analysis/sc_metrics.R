library(Seurat)
source("functions/metrics.R")

dataname <- list.dirs("DATASETS/", recursive = FALSE) |> basename()

# algorithm <- list.dirs("results/compare/", recursive = FALSE) |> basename()
algorithm <- c(
  "scFCAG",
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
metrics <- c("ARI", "NMI", "AMI", "Accuracy", "Purity", "Silhouette")
metrics_array <- array(
  dim = c(17, 12, 6),
  dimnames = list(dataname, algorithm, metrics)
)

# 计算指标
# algorithm <- "scFCAG"
# metrics_array <- readRDS("results/compare/metrics.rds")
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
  # algorithm <- names(meta.data)
  # algorithm <- algorithm[-grep("truth", algorithm)]
  for (m in algorithm) {
    message(dn, m)
    metrics_array[dn, m, "ARI"] <- calc_ari(
      meta.data$truth,
      meta.data[[m]]
    )
    metrics_array[dn, m, "NMI"] <- calc_nmi(
      meta.data$truth,
      meta.data[[m]]
    )
    metrics_array[dn, m, "AMI"] <- calc_ami(
      meta.data$truth,
      meta.data[[m]]
    )
    metrics_array[dn, m, "Accuracy"] <- calc_accuracy(
      meta.data$truth,
      meta.data[[m]]
    )
    metrics_array[dn, m, "Purity"] <- calc_purity(
      meta.data$truth,
      meta.data[[m]]
    )
    sil <- bluster::approxSilhouette(
      FetchData(sc, vars = c("umap_1", "umap_2")),
      meta.data[[m]]
    )
    metrics_array[dn, m, "Silhouette"] <- mean(sil$width)
  }
}

saveRDS(metrics_array, "results/compare/metrics.rds")
metrics_array[,, "ARI"]

library(ggplot2)

metrics_array <- readRDS("results/compare/metrics.rds")
metrics_array <- metrics_array[, c(1:4, 7, 9:12), ]
color <- c(
  "CHOIR" = "#4E79A7",
  "CIDR" = "#A0CBE8",
  "ANCHOR" = "#E15759",
  "GiniClust3" = "#FFBE7D",
  # "MAGIC" = "#59A14F",
  # "SAVER" = "#8CD17D",
  "SC3" = "#B6992D",
  "dropClust" = "#F1CE63",
  # "scImpute" = "#499894",
  "scSHC" = "#86BCB6",
  "scSimGCL" = "#F28E2B",
  "Seurat" = "#FF9D9A"
)
# dimnames(metrics_array)[[2]][1] <- "ANCHOR"
# method_names <- dimnames(metrics_array)[[2]]
method_names <- c(
  "ANCHOR",
  "CIDR",
  "dropClust",
  "GiniClust3",
  # "MAGIC",
  # "SAVER",
  "SC3",
  # "scImpute",
  "scSHC",
  "scSimGCL",
  "Seurat",
  "CHOIR"
)
plot_list <- list()
for (i in dimnames(metrics_array)[[3]]) {
  method_metrics <- metrics_array[,, i]
  metrics_df <- as.data.frame(method_metrics)
  metrics_df$slice <- rownames(metrics_df)
  long_table <- metrics_df |>
    tidyr::pivot_longer(cols = method_names, names_to = "method")
  long_table$method <- factor(
    long_table$method,
    # levels = apply(method_metrics, MARGIN = 2, FUN = function(x) {
    #   median(x = x, na.rm = TRUE)
    # }) |>
    #   sort() |>
    #   names(),
    levels = rev(method_names),
    ordered = TRUE
  )
  plot_list[[i]] <- long_table |>
    ggplot(aes(x = method, y = value, fill = method)) +
    geom_boxplot() +
    labs(y = i, x = NULL, fill = NULL) +
    scale_fill_manual(values = color) +
    theme_bw() +
    coord_flip() +
    theme(
      legend.position = "none",
      panel.grid = element_blank(),
      axis.text = element_text(size = 12)
    )
  p <- long_table |>
    ggplot(aes(x = method, y = value, fill = method)) +
    geom_boxplot(
      box.linewidth = 0.3,
      median.linewidth = 0.3,
      whisker.linewidth = 0.3,
      outlier.size = 0.5
    ) +
    labs(y = i, x = NULL, fill = NULL) +
    scale_fill_manual(values = color) +
    theme_bw() +
    coord_flip() +
    theme(
      line = element_line(linewidth = 0.5),
      legend.position = "none",
      panel.grid = element_blank(),
      axis.text = element_text(size = 8)
    )
  ggsave("results/compare/nmi.pdf", p, width = 55, height = 55, units = "mm")
}
p <- ggpubr::ggarrange(plotlist = plot_list, ncol = 6, nrow = 1)
# ggsave("results/compare/metrics2.png", plot = p, width = 24, height = 4)
# ggsave("results/compare/metrics2.pdf", plot = p, width = 24, height = 4)
ggsave("results/compare/metrics3.pdf", plot = p, width = 24, height = 4)

# 雷达图
dimnames(metrics_array)
metrics_array[,,]
method_mean_metrics <- apply(metrics_array, MARGIN = c(2, 3), mean)
method_mean_metrics <- as.data.frame(method_mean_metrics)

max_min <- data.frame(
  ARI = c(1, 0),
  NMI = c(1, 0),
  AMI = c(1, 0),
  Accuracy = c(1, 0),
  Purity = c(1, 0),
  Silhouette = c(1, 0)
)
df_final <- rbind(max_min, method_mean_metrics)

# 设置颜色 (使用不同色调)
# colors_border <- rainbow(nrow(method_mean_metrics))
colors_border <- c(
  "CHOIR" = "#4E79A7",
  "CIDR" = "#A0CBE8",
  "ANCHOR" = "#E15759",
  "GiniClust3" = "#FFBE7D",
  # "MAGIC" = "#59A14F",
  # "SAVER" = "#8CD17D",
  "SC3" = "#B6992D",
  "dropClust" = "#F1CE63",
  # "scImpute" = "#499894",
  "scSHC" = "#86BCB6",
  "scSimGCL" = "#F28E2B",
  "Seurat" = "#FF9D9A"
)
colors_border <- colors_border[rownames(method_mean_metrics)]
colors_in <- scales::alpha(colors_border, 0.1) # 设置透明度

pdf("results/compare/metrics_radar2.pdf", width = 7, height = 7)
# # 绘图
fmsb::radarchart(
  df_final,
  axistype = 1,
  # 线的设置
  pcol = colors_border,
  plwd = 2,
  plty = 1,
  # 网格设置
  cglcol = "grey",
  cglty = 1,
  axislabcol = "grey",
  caxislabels = seq(0, 1, 0.25),
  cglwd = 0.8,
  # 标签设置
  vlcex = 0.8
)

# # 添加图例
legend(
  x = "right",
  legend = rownames(method_mean_metrics),
  bty = "n",
  pch = 20,
  col = colors_border,
  text.col = "black",
  cex = 0.7,
  pt.cex = 1.5
)
dev.off()

# plot_data_avg <- df %>%
#   summarise(across(c(ARI, NMI, AMI, Accuracy, Purity), mean))

# mm_to_pt <- 2.845
# method_mean_metrics <- cbind.data.frame(
#   data.frame(method = rownames(method_mean_metrics)),
#   method_mean_metrics
# )
# p <- ggradar::ggradar(
#   method_mean_metrics,
#   values.radar = c(0, 0.5, 1),
#   # group.colours = colors_border,
#   grid.label.size = 8 / mm_to_pt,
#   axis.label.size = 8 / mm_to_pt,
#   grid.line.width = 0.5,
#   group.point.size = 0.5,
#   group.line.width = 0.5
# ) +
#   NoLegend()
# p + scale_colour_manual(values = colors_border)
# ggsave(
#   "results/parameter/metrics_radar.png",
#   p,
#   width = 60,
#   height = 50,
#   units = "mm"
# )
# ggsave(
#   "results/parameter/metrics_radar.pdf",
#   p,
#   width = 60,
#   height = 50,
#   units = "mm"
# )
