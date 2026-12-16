library(Seurat)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
result_dir <- args[1L]
source("functions/metrics.R")
slice <- "151672"
methods <- c("ground truth", "AnCHoR", "STMIGCL", "STAGATE",
             "SpaGCN", "BayesSpace", "stLearn", "Leiden")
colors <- c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948",
            "#B07AA1", "#FF9DA7")

spatial_dir <- "results/spatial_compare"
image_data <- readRDS(file.path(result_dir, "151672_image.rds"))
legacy <- read.csv(file.path(spatial_dir, "method_results", paste0("s", slice, "_labels.csv")))
archived_ari <- readRDS(file.path(spatial_dir, "metrics.rds"))[slice, , "ARI"]
best <- read.csv(file.path(result_dir, "metrics8_latest_best_seeds.csv"),
                 colClasses = c(slice = "character"))
selected <- best[best$slice == slice, ]
current <- readRDS(file.path(result_dir, "predictions", paste0(slice, ".rds")))$labels
ids <- image_data$ids
matched <- match(ids, current$barcode)
stopifnot(nrow(selected) == 1L, selected$neighbor_weight == 0.5,
          nrow(legacy) == length(ids), !anyDuplicated(current$barcode), !anyNA(matched),
          identical(as.character(legacy$truth), as.character(current$truth[matched])))
legacy[["AnCHoR"]] <- current[[sprintf("neighbor_50_%d_refined", selected$ARI_seed)]][matched]
stopifnot(!anyNA(legacy[["AnCHoR"]]),
          abs(calc_ari(legacy$truth, legacy[["AnCHoR"]]) - selected$ARI) < 1e-10)
archived_methods <- setdiff(methods, c("ground truth", "AnCHoR"))
for (method in archived_methods) {
  stopifnot(abs(calc_ari(legacy$truth, legacy[[method]]) - archived_ari[[method]]) < 1e-10)
}

keep <- !is.na(legacy$truth) & nzchar(legacy$truth)
labels <- legacy[keep, ]
labels[["ground truth"]] <- factor(labels$truth,
                                  levels = c(paste0("Layer", 1:6), "WM"), ordered = TRUE)
ari <- c("AnCHoR" = selected$ARI, archived_ari[archived_methods])

# SpatialDimPlot requires a Seurat object. Only the image and labels are plotted.
plot_cells <- ids[keep]
placeholder <- Matrix::sparseMatrix(i = rep(1L, length(plot_cells)), j = seq_along(plot_cells),
                                     x = 1, dimnames = list("placeholder", plot_cells))
st <- CreateSeuratObject(CreateAssayObject(counts = placeholder), assay = "Spatial")
st[["slice1"]] <- subset(image_data$tissue, cells = plot_cells)

panels <- lapply(methods, function(method) {
  Idents(st) <- droplevels(as.factor(labels[[method]]))
  method_colors <- setNames(colors[seq_along(levels(Idents(st)))], levels(Idents(st)))
  title <- if (method == "ground truth") method else sprintf("%s  ARI: %.3f", method, ari[[method]])
  SpatialDimPlot(st, images = "slice1", image.alpha = 0.5, cols = method_colors,
                 pt.size.factor = 2.5, combine = FALSE)[[1L]] +
    labs(title = title, colour = "ident", fill = "ident") +
    theme(plot.title = element_text(size = 11, hjust = 0, margin = margin(b = 3)),
          legend.title = element_text(size = 8.5), legend.text = element_text(size = 8),
          legend.key.height = grid::unit(3.1, "mm"),
          legend.spacing.x = grid::unit(1, "mm"),
          legend.box.spacing = grid::unit(2, "mm"),
          plot.margin = margin(3, 5, 3, 3))
})
figure <- patchwork::wrap_plots(panels, nrow = 2L, ncol = 4L, byrow = TRUE)
stem <- file.path(result_dir, "151672_spatial_latest")
ggsave(paste0(stem, ".png"), plot = figure, device = ragg::agg_png,
       width = 12.3, height = 5.1, dpi = 300, bg = "white")
ggsave(paste0(stem, ".pdf"), plot = figure, width = 12.3, height = 5.1, bg = "white")
message("151672 AnCHoR seed ", selected$ARI_seed, ", ARI ", round(selected$ARI, 6),
        ", annotated spots ", sum(keep))
