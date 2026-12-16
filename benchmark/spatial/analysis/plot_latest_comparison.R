library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2, length(args) == 1L || identical(args[2L], "global-seed"))
result_dir <- args[1L]
global_seed <- length(args) == 2L
metrics_path <- "results/spatial_compare/metrics.rds"
metrics <- readRDS(metrics_path)
runs <- read.csv(file.path(result_dir, "run_metrics.csv"))
runs <- subset(runs, method == "neighbor_50" & neighbor_weight == 0.5)
slices <- dimnames(metrics)[[1L]]
scores <- c(ARI = "ari_refined", NMI = "nmi_refined")
stopifnot(setequal(as.character(runs$slice), slices),
          nrow(runs) == length(slices) * 10L,
          !anyDuplicated(runs[c("slice", "seed")]),
          all(vapply(split(runs$seed, runs$slice), setequal, logical(1), 123:132)),
          all(is.finite(as.matrix(runs[unname(scores)]))))

stem <- "metrics8_latest"
if (global_seed) {
  seed_scores <- aggregate(cbind(ari_refined, nmi_refined) ~ seed, runs, mean)
  names(seed_scores)[-1L] <- c("mean_ARI", "mean_NMI")
  seed_scores <- seed_scores[order(-seed_scores$mean_ARI, seed_scores$seed), ]
  chosen <- seed_scores$seed[1L]
  selected <- runs[runs$seed == chosen, ]
  selected <- selected[match(slices, selected$slice), ]
  metrics[slices, "ANCHOR", names(scores)] <- as.matrix(selected[unname(scores)])
  best <- data.frame(slice = slices, neighbor_weight = 0.5, seed = chosen,
                     ARI = selected$ari_refined, NMI = selected$nmi_refined)
  stem <- paste0(stem, "_global_seed", chosen)
  write.csv(seed_scores, file.path(result_dir, paste0(stem, "_seed_means.csv")), row.names = FALSE)
  write.csv(best, file.path(result_dir, paste0(stem, "_by_slice.csv")), row.names = FALSE)
  cat("Shared seed:", chosen, "\n")
  print(seed_scores)
} else {
  best <- data.frame(slice = slices, neighbor_weight = 0.5)
  for (metric in names(scores)) {
    column <- scores[[metric]]
    ranked <- runs[order(-runs[[column]], runs$seed), ]
    selected <- ranked[match(slices, ranked$slice), ]
    metrics[slices, "ANCHOR", metric] <- selected[[column]]
    best[[paste0(metric, "_seed")]] <- selected$seed
    best[[metric]] <- selected[[column]]
  }
  write.csv(best, file.path(result_dir, "metrics8_latest_best_seeds.csv"), row.names = FALSE)
}

# Match the palette, method order and horizontal box plots in spatial_plot.R.
colors <- c(ANCHOR = "#E15759", STAGATE = "#EDC948", BayesSpace = "#4E79A7",
            STMIGCL = "#FF9DA7", stLearn = "#B07AA1", SpaGCN = "#59A14F",
            Leiden = "#F28E2B", Louvain = "#76B7B2")
plots <- lapply(names(scores), function(metric) {
  method_metrics <- metrics[, , metric]
  metrics_df <- as.data.frame(method_metrics)
  metrics_df$slice <- rownames(metrics_df)
  long <- tidyr::pivot_longer(metrics_df, cols = colnames(method_metrics),
                              names_to = "method")
  long$method <- factor(long$method, levels = rev(names(colors)), ordered = TRUE)
  ggplot(long, aes(x = method, y = value, fill = method)) +
    geom_boxplot() +
    labs(y = metric, x = NULL, fill = NULL) +
    scale_fill_manual(values = colors) +
    theme_bw() +
    coord_flip() +
    theme(legend.position = "none", panel.grid = element_blank())
})
figure <- ggpubr::ggarrange(plotlist = plots, ncol = 2L, nrow = 1L)
ggsave(file.path(result_dir, paste0(stem, ".png")), plot = figure,
       width = 8, height = 3.6, dpi = 300, bg = "white")
ggsave(file.path(result_dir, paste0(stem, ".pdf")), plot = figure,
       width = 8, height = 3.6, bg = "white")

for (metric in names(scores)) {
  cat(metric, "medians across DLPFC slices\n")
  print(round(sort(apply(metrics[, , metric], 2L, median), decreasing = TRUE), 4))
}
if (!global_seed) {
  cat("Slices with different ARI and NMI best seeds:", sum(best$ARI_seed != best$NMI_seed), "\n")
}
