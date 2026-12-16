plot_updated_radar <- function(legacy, current, output_dir) {
  axes <- c("ARI", "NMI", "AMI", "Accuracy", "Purity", "Silhouette")
  palette <- c("ANCHOR" = "#E15759", "CIDR" = "#A0CBE8", "dropClust" = "#F1CE63",
               "GiniClust3" = "#FFBE7D", "SC3" = "#B6992D", "scSHC" = "#86BCB6",
               "scSimGCL" = "#F28E2B", "Seurat" = "#FF9D9A", "CHOIR" = "#4E79A7")
  datasets <- dimnames(legacy)[[1L]]
  current <- as.data.frame(current)
  stopifnot(setequal(datasets, current$dataset), !anyDuplicated(current$dataset))
  values <- legacy[, names(palette), axes]
  values[, "ANCHOR", ] <- as.matrix(current[match(datasets, current$dataset), axes, drop = FALSE])
  means <- apply(values, c(2L, 3L), mean)

  # Match the six axes, section widths, and color-key placement of the reference.
  draw <- function() {
    par(mar = rep(0, 4L), family = "sans", fg = "#2d2d2d")
    plot.new()
    plot.window(c(-1.13, 1.67), c(-1.20, 1.20), asp = 1, xaxs = "i", yaxs = "i")
    angles <- pi / 2 + seq.int(0L, 5L) * pi / 3
    x <- cos(angles)
    y <- sin(angles)
    rings <- seq(0.2, 1, by = 0.2)
    for (r in rings) polygon(r * x, r * y, border = "#b6b6b6", lwd = 0.9)
    segments(0.2 * x, 0.2 * y, x, y, col = "#c3c3c3", lwd = 0.75)
    text(-0.068, rings, labels = format(seq(0, 1, by = 0.25), nsmall = 2),
         cex = 0.50, col = "#a0a0a0", adj = c(1, 0.5))

    for (method in rownames(means)) {
      radius <- 0.2 + 0.8 * means[method, ]
      polygon(radius * x, radius * y, lwd = 1.15, border = palette[[method]])
    }
    text(1.15 * x, 1.13 * y, labels = axes, cex = 0.72, col = "#282828",
         adj = c(0.5, 0.5))
    legend(x = 0.995, y = 0.45, legend = names(palette), col = palette,
           pch = 20, pt.cex = 0.9, cex = 0.63, bty = "n", y.intersp = 0.85,
           x.intersp = 0.48, xjust = 0, yjust = 1, xpd = NA)
  }

  stem <- file.path(output_dir, "metrics_radar_updated_seed130")
  grDevices::pdf(paste0(stem, ".pdf"), width = 3.55, height = 3.03, pointsize = 10)
  draw()
  grDevices::dev.off()
  grDevices::png(paste0(stem, ".png"), width = 3.55, height = 3.03, units = "in",
                 res = 360, pointsize = 10)
  draw()
  grDevices::dev.off()
  means
}
