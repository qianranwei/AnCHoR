args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
result_dir <- args[1L]
source("functions/metrics.R")

axes <- c("ARI", "NMI", "AMI", "Accuracy", "Purity")
palette <- c(BayesSpace = "#4E79A7", AnCHoR = "#E15759", Leiden = "#F28E2B",
             Louvain = "#76B7B2", SpaGCN = "#59A14F", STAGATE = "#EDC948",
             stLearn = "#B07AA1", STMIGCL = "#FF9DA7")
metrics <- readRDS("results/spatial_compare/metrics.rds")
slices <- dimnames(metrics)[[1L]]
best <- read.csv(file.path(result_dir, "metrics8_latest_best_seeds.csv"),
                 colClasses = c(slice = "character"))
stopifnot(setequal(slices, best$slice), !anyDuplicated(best$slice),
          all(best$neighbor_weight == 0.5))
best <- best[match(slices, best$slice), ]

# Keep the DLPFC archive's metric definitions and the box plots' seed selection.
anchor <- do.call(rbind, lapply(seq_len(nrow(best)), function(i) {
  row <- best[i, ]
  predictions <- readRDS(file.path(result_dir, "predictions", paste0(row$slice, ".rds")))$labels
  ari_labels <- predictions[[sprintf("neighbor_50_%d_refined", row$ARI_seed)]]
  nmi_labels <- predictions[[sprintf("neighbor_50_%d_refined", row$NMI_seed)]]
  truth <- predictions$truth
  truth[!nzchar(truth, keepNA = TRUE)] <- NA_character_
  stopifnot(length(ari_labels) == length(truth), length(nmi_labels) == length(truth),
            !anyNA(ari_labels), !anyNA(nmi_labels),
            abs(calc_ari(truth, ari_labels) - row$ARI) < 1e-10,
            abs(calc_nmi(truth, nmi_labels) - row$NMI) < 1e-10)
  data.frame(row, AMI = calc_ami(truth, ari_labels),
             Accuracy = calc_accuracy(truth, ari_labels),
             Purity = calc_purity(truth, ari_labels))
}))
write.csv(anchor, file.path(result_dir, "metrics_radar_latest_by_slice.csv"), row.names = FALSE)
metrics[, "ANCHOR", axes] <- as.matrix(anchor[axes])
dimnames(metrics)[[2L]][dimnames(metrics)[[2L]] == "ANCHOR"] <- "AnCHoR"
means <- apply(metrics[, names(palette), axes], c(2L, 3L), mean)
stopifnot(all(is.finite(means)), all(means >= 0 & means <= 1))
write.csv(data.frame(method = rownames(means), means, row.names = NULL),
          file.path(result_dir, "metrics_radar_latest_means.csv"), row.names = FALSE)

# Adapt the single-cell radar's polygon grid and right-hand legend to five axes.
draw <- function() {
  par(mar = rep(0, 4L), family = "sans", fg = "#2D2D2D")
  plot.new()
  plot.window(c(-1.35, 2.23), c(-1.10, 1.20), asp = 1, xaxs = "i", yaxs = "i")
  angles <- pi / 2 + seq_along(axes) * 2 * pi / length(axes) - 2 * pi / length(axes)
  x <- cos(angles)
  y <- sin(angles)
  rings <- seq(0.2, 1, by = 0.2)
  for (r in rings) polygon(r * x, r * y, border = "#B8B8B8", lwd = 0.85)
  segments(0.2 * x, 0.2 * y, x, y, col = "#C3C3C3", lwd = 0.7)
  text(-0.035, rings, labels = c("0", "0.25", "0.50", "0.75", "1"),
       cex = 0.67, col = "#777777", adj = c(1, 0.5))

  draw_order <- c(setdiff(rownames(means), "AnCHoR"), "AnCHoR")
  for (method in draw_order) {
    radius <- 0.2 + 0.8 * means[method, ]
    polygon(radius * x, radius * y, lwd = if (method == "AnCHoR") 1.9 else 1.2,
            border = palette[[method]])
  }
  text(1.15 * x, 1.12 * y, labels = axes, cex = 1.02, col = "#282828",
       adj = c(0.5, 0.5))
  legend(x = 1.02, y = 0.11, legend = names(palette), col = palette,
         pch = 20, pt.cex = 1.1, cex = 0.86, bty = "n", y.intersp = 0.95,
         x.intersp = 0.56, xjust = 0, yjust = 1)
}

stem <- file.path(result_dir, "metrics_radar_latest")
grDevices::pdf(paste0(stem, ".pdf"), width = 5.25, height = 3.7, pointsize = 11)
draw()
invisible(grDevices::dev.off())
ragg::agg_png(paste0(stem, ".png"), width = 5.25, height = 3.7, units = "in",
              res = 320, pointsize = 11, background = "white")
draw()
invisible(grDevices::dev.off())
print(round(means, 4))
