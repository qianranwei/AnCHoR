#' Visualization Selected Anchor
#'
#' @param seurat_object Seurat object.
#' @param coord_type "umap" or "spatial".
#' @param color color for cell not anchor.
#' @param pt_size point size
#'
#' @return A ggplot object
#' @export
#'
plot_anchor <- function(
  seurat_object,
  coord_type = "umap",
  color = c("red", "grey"),
  pt_size = 1
) {
  anchors <- rep("other", ncol(seurat_object))
  anchors[seurat_object$is_anchor] <- "anchor"
  Seurat::Idents(seurat_object) <- factor(
    anchors,
    levels = c("anchor", "other"),
    ordered = TRUE
  )
  if (coord_type == "umap") {
    p <- Seurat::DimPlot(
      seurat_object,
      reduction = "umap",
      cols = c("other" = color[2], "anchor" = color[1]),
      order = c("anchor", "other")
    )
  } else if (coord_type == "spatial") {
    p <- Seurat::SpatialDimPlot(
      seurat_object,
      cols = c("other" = color[2], "anchor" = color[1]),
      pt.size.factor = pt_size
    )
  }
  return(p)
}
