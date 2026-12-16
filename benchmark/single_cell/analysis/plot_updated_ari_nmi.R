plot_updated_ari_nmi <- function(history_path, current_path, output_dir) {
  metrics <- readRDS(history_path)
  current <- utils::read.csv(current_path)
  datasets <- dimnames(metrics)[[1L]]
  stopifnot(length(datasets) == 17L, nrow(current) == length(datasets),
            !anyDuplicated(current$dataset), setequal(datasets, current$dataset))
  current <- current[match(datasets, current$dataset), ]
  stopifnot(all(is.finite(current$ari_current)), all(is.finite(current$nmi_current)))
  seeds <- unique(current$current_seed)
  suffix <- if (length(seeds) == 1L && is.finite(seeds)) {
    paste0("_updated_seed", seeds)
  } else {
    "_updated"
  }
  if ("scFCAG" %in% dimnames(metrics)[[2L]]) {
    dimnames(metrics)[[2L]][dimnames(metrics)[[2L]] == "scFCAG"] <- "ANCHOR"
  }
  stopifnot(isTRUE(all.equal(unname(metrics[, "ANCHOR", "ARI"]), current$ari_old)),
            isTRUE(all.equal(unname(metrics[, "ANCHOR", "NMI"]), current$nmi_old)))
  metrics[, "ANCHOR", "ARI"] <- current$ari_current
  metrics[, "ANCHOR", "NMI"] <- current$nmi_current

  # Match the order, palette, theme, and page size in sc_metrics.R.
  methods <- c("ANCHOR", "CIDR", "dropClust", "GiniClust3", "SC3",
               "scSHC", "scSimGCL", "Seurat", "CHOIR")
  colors <- c("CHOIR" = "#4E79A7", "CIDR" = "#A0CBE8", "ANCHOR" = "#E15759",
              "GiniClust3" = "#FFBE7D", "SC3" = "#B6992D", "dropClust" = "#F1CE63",
              "scSHC" = "#86BCB6", "scSimGCL" = "#F28E2B", "Seurat" = "#FF9D9A")

  for (metric in c("ARI", "NMI")) {
    data <- as.data.frame(metrics[, methods, metric])
    data$dataset <- rownames(data)
    long <- tidyr::pivot_longer(data, cols = dplyr::all_of(methods), names_to = "method")
    long$method <- factor(long$method, levels = rev(methods), ordered = TRUE)
    stopifnot(all(table(long$method) == 17L), all(is.finite(long$value)))
    plot <- ggplot2::ggplot(long, ggplot2::aes(x = method, y = value, fill = method)) +
      ggplot2::geom_boxplot(box.linewidth = 0.3, median.linewidth = 0.3,
                            whisker.linewidth = 0.3, outlier.size = 0.5) +
      ggplot2::labs(y = metric, x = NULL, fill = NULL) +
      ggplot2::scale_fill_manual(values = colors) +
      ggplot2::theme_bw() +
      ggplot2::coord_flip() +
      ggplot2::theme(line = ggplot2::element_line(linewidth = 0.5),
                     legend.position = "none", panel.grid = ggplot2::element_blank(),
                     axis.text = ggplot2::element_text(size = 8))
    ggplot2::ggsave(file.path(output_dir, paste0(tolower(metric), suffix, ".pdf")),
                    plot, width = 55, height = 55, units = "mm")
    message(metric, ": ", nrow(long), " scores across ", length(methods), " methods")
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) {
    stop("Usage: Rscript plot_updated_ari_nmi.R metrics.rds current_scores.csv output_directory")
  }
  plot_updated_ari_nmi(args[1L], args[2L], args[3L])
}
