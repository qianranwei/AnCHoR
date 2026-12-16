library(Seurat)
library(ggplot2)
library(patchwork)

# 箱线图
color <- c(
  "ANCHOR" = "#E15759",
  "STAGATE" = "#EDC948",
  "BayesSpace" = "#4E79A7",
  "STMIGCL" = "#FF9DA7",
  "stLearn" = "#B07AA1",
  "SpaGCN" = "#59A14F",
  "Leiden" = "#F28E2B",
  "Louvain" = "#76B7B2"
)
metrics_array <- readRDS("results/spatial_compare/metrics.rds")
# dimnames(metrics_array)[[2]][2] <- "ANCHOR"
# m <- "ARI"
# method_names <- dimnames(metrics_array)[[2]]
# method_names <- method_names[c(2:4, 1, 5:8)]
plot_list <- list()
for (i in dimnames(metrics_array)[[3]]) {
  method_metrics <- metrics_array[,, i]
  metrics_df <- as.data.frame(method_metrics)
  metrics_df$slice <- rownames(metrics_df)
  long_table <- metrics_df |>
    tidyr::pivot_longer(cols = colnames(method_metrics), names_to = "method")
  long_table$method <- factor(
    long_table$method,
    # levels = apply(method_metrics, MARGIN = 2, FUN = median) |>
    #   sort() |>
    #   names(),
    levels = rev(names(color)),
    ordered = TRUE
  )
  plot_list[[i]] <- long_table |>
    ggplot(aes(x = method, y = value, fill = method)) +
    geom_boxplot() +
    labs(y = i, x = NULL, fill = NULL) +
    scale_fill_manual(values = color) +
    theme_bw() +
    coord_flip() +
    theme(legend.position = "none", panel.grid = element_blank())
}
p <- ggpubr::ggarrange(plotlist = plot_list, ncol = 3, nrow = 2)
ggsave(
  "results/spatial_compare/metrics8.png",
  plot = p,
  width = 10,
  height = 6
)
ggsave(
  "results/spatial_compare/metrics8.pdf",
  plot = p,
  width = 10,
  height = 6
)

# 雷达图
dimnames(metrics_array)
method_mean_metrics <- apply(metrics_array, MARGIN = c(2, 3), mean)
method_mean_metrics <- as.data.frame(method_mean_metrics)
# rownames(method_mean_metrics)[2] <- "scFCAG"

max_min <- data.frame(
  ARI = c(1, 0),
  NMI = c(1, 0),
  AMI = c(1, 0),
  Accuracy = c(1, 0),
  Purity = c(1, 0)
)
df_final <- rbind(max_min, method_mean_metrics)

# 设置颜色 (使用不同色调)
# colors_border <- rainbow(nrow(method_mean_metrics))
colors_border <- c(
  "ANCHOR" = "#E15759",
  "STAGATE" = "#EDC948",
  "BayesSpace" = "#4E79A7",
  "STMIGCL" = "#FF9DA7",
  "stLearn" = "#B07AA1",
  "SpaGCN" = "#59A14F",
  "Leiden" = "#F28E2B",
  "Louvain" = "#76B7B2"
)
colors_border <- colors_border[rownames(method_mean_metrics)]
colors_in <- scales::alpha(colors_border, 0.1) # 设置透明度

pdf("results/spatial_compare/metrics_radar.pdf", width = 7, height = 7)
# 绘图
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

# 添加图例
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

# spatial plot
metrics_array <- readRDS("results/spatial_compare/metrics.rds")
dimnames(metrics_array)[[2]][2] <- "AnCHoR"
st_list <- readRDS("results/spatial_compare/st_list.rds")
color <- paletteer::palettes_d$ggthemes$Tableau_10
method_names <- c(
  "AnCHoR",
  "STAGATE",
  "BayesSpace",
  "STMIGCL",
  "stLearn",
  "SpaGCN",
  "Leiden",
  "Louvain"
)
slice <- list.files("E:/Data/stRNA/DLPFC/")
plot_list <- list()
for (s in slice) {
  # st <- Load10X_Spatial(
  #   data.dir = paste0(datadir, s)
  # )
  st <- st_list[[s]]
  meta.data <- read.table(
    paste0("results/spatial_compare/method_results/s", s, "_labels.csv"),
    header = TRUE,
    sep = ","
  )
  names(meta.data)[grep("cfcag", names(meta.data))] <- "AnCHoR"
  rownames(meta.data) <- colnames(st)
  st <- AddMetaData(st, meta.data)
  # dir.create(paste0("results/spatial_compare/spatial_plot/", s))
  st <- subset(st, subset = layer_guess != "NA") |>
    suppressWarnings()
  Idents(st) <- factor(
    st$truth,
    levels = c(
      "Layer1",
      "Layer2",
      "Layer3",
      "Layer4",
      "Layer5",
      "Layer6",
      "WM"
    ),
    ordered = TRUE
  )
  color_used <- color[1:length(levels(Idents(st)))]
  names(color_used) <- levels(Idents(st))
  p <- SpatialDimPlot(
    st,
    image.alpha = 0.5,
    cols = color_used,
    pt.size.factor = 2.5
  )
  # plot_list[[paste0(s, "_truth")]] <- p + ggtitle("ground truth")
  plot_list[[s]][["truth"]] <- p + ggtitle(paste0(s, "   Mannual annotation"))
  # ggsave(
  #   paste0(
  #     "results/spatial_compare/spatial_plot/",
  #     s,
  #     "/truth_spatial_plot.png"
  #   ),
  #   p,
  #   width = 5,
  #   height = 5
  # )
  # ggsave(
  #   paste0(
  #     "results/spatial_compare/spatial_plot/",
  #     s,
  #     "/truth_spatial_plot.pdf"
  #   ),
  #   p,
  #   width = 5,
  #   height = 5
  # )
  for (m in method_names) {
    message("slice: ", s, "  method: ", m)
    # st@meta.data[[m]] <- meta.data[[m]]
    spot_labels <- st@meta.data[[m]]

    Idents(st) <- spot_labels |> factor()
    color_used <- color[1:length(levels(Idents(st)))]
    names(color_used) <- levels(Idents(st))
    p <- SpatialDimPlot(
      st,
      image.alpha = 0.5,
      cols = color_used,
      pt.size.factor = 2.5
    )
    # plot_list[[paste0(s, "_", m)]] <- p +
    plot_list[[s]][[m]] <- p +
      ggtitle(paste0(
        m,
        "  ARI: ",
        round(metrics_array[s, m, "ARI"], digits = 3)
      ))
    # ggsave(
    #   paste0(
    #     "results/spatial_compare/spatial_plot/",
    #     s,
    #     "/",
    #     m,
    #     "_spatial_plot.png"
    #   ),
    #   p,
    #   width = 5,
    #   height = 5
    # )
    # ggsave(
    #   paste0(
    #     "results/spatial_compare/spatial_plot/",
    #     s,
    #     "/",
    #     m,
    #     "_spatial_plot.pdf"
    #   ),
    #   p,
    #   width = 5,
    #   height = 5
    # )
  }
  p <- (plot_list[[s]][[1]] |
    wrap_plots(plot_list[[s]][-1], nrow = 2)) +
    plot_layout(widths = c(1, 4))
  ggsave(
    # "results/spatial_compare/spatial_plot/combn_spatial_plot.png",
    paste0(
      "results/spatial_compare/spatial_plot/combn/",
      s,
      "_spatial_plot.pdf"
    ),
    p,
    units = "mm",
    width = 180 * 2.5,
    height = 60 * 2.5
    # scale = 1 / 4
  )
}

slice_series <- matrix(slice, nrow = 3, byrow = TRUE)
rownames(slice_series) <- paste("series", 1:3, sep = "_")
for (i in 1:3) {
  plot_series_list <- list()
  for (j in 1:4) {
    plot_series_list[[j]] <- (plot_list[[slice_series[i, j]]][[1]] |
      wrap_plots(plot_list[[slice_series[i, j]]][-1], nrow = 2)) +
      plot_layout(widths = c(1, 4))
  }
  p <- wrap_plots(plot_series_list, nrow = 4)
  ggsave(
    # "results/spatial_compare/spatial_plot/combn_spatial_plot.png",
    paste0(
      "results/spatial_compare/spatial_plot/combn/series_",
      i,
      "_spatial_plot.png"
    ),
    p,
    units = "mm",
    width = 180 * 2.5,
    height = 60 * 2.5 * 4
    # scale = 1 / 4
  )
}

# p <- wrap_plots(plot_list, nrow = 12)
# p <- ggpubr::ggarrange(plotlist = plot_list[[dn]], nrow = 2, ncol = 7)
# p <- ggpubr::as_ggplot(p)
