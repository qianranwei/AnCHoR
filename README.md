
<!-- README.md is generated from README.Rmd. Please edit that file -->

# AnCHoR

<!-- badges: start -->

<!-- badges: end -->

**AnCHoR** is a highly scalable and unified computational framework in
R, offering rapid execution and low memory consumption for the analysis
of large-scale single-cell RNA sequencing (scRNA-seq) and Spatially
Resolved Transcriptomics (SRT) datasets.

By shifting the paradigm from computationally expensive full-graph
construction to an efficient **anchor-based bipartite graph strategy**,
AnCHoR gracefully reduces quadratic computational complexity. It
provides a robust, all-in-one environment for deciphering cellular
heterogeneity, identifying spatial tissue architectures, and
transferring annotations across datasets.

## ✨ Key Features

AnCHoR seamlessly harmonizes three interconnected analytical tasks
within a single architecture:

- **Rapid Single-Cell Clustering:** Achieves highly scalable
  unsupervised clustering through the uniform selection of
  representative anchors and iterative optimization of anchor labels.
- **Spatial Domain Identification:** Precisely delineates higher-order
  tissue architectures (spatial domains) in SRT data by integrating
  physical spatial coordinates into the bipartite graph model.
- **Clustering-Free Label Transfer:** Facilitates ultra-fast cell-type
  annotation by establishing a bipartite mapping between annotated
  reference cells and newly inputted query cells, bypassing the need for
  re-clustering.

<img src="man/figures/Plots1.jpg" alt="" width="100%" />

## Installation

``` r
devtools::install_github("qianranwei/AnCHoR")
```

## Example

``` r
library(AnCHoR)
library(ggplot2)
```

### Generate simulated data

``` r
sc1 <- generate_sim_data(n_clusters = 5,seed_counts = 123)
sc1 <- sc1 |>
  NormalizeData() |>
  FindVariableFeatures() |>
  ScaleData() |>
  RunPCA() |>
  RunUMAP(dims = 1:30)
p1 <- DimPlot(sc1, label = TRUE) + NoLegend() + ggtitle("Data 1 Ground Truth")
```

### Task 1: Single-cell clustering

``` r
sc1 <- AnCHoR_cluster(seu_obj = sc1,n.clusters = 5)
p2 <- DimPlot(sc1, label = TRUE) + NoLegend() + ggtitle("AnCHoR Predict")
p3 <- plot_anchor(sc1) +
  ggtitle("Anchor Label") +
  theme(legend.position = "bottom")
p1 | p2 | p3
```

<img src="man/figures/README-task1-1.png" alt="" width="100%" />

### Task 2: Label transfer for cross-dataset cell type annotation

``` r
sc2 <- generate_sim_data(n_clusters = 5,seed_counts = 124)
sc2 <- sc2 |>
  NormalizeData() |>
  FindVariableFeatures() |>
  ScaleData() |>
  RunPCA() |>
  RunUMAP(dims = 1:30)
p4 <- DimPlot(sc2, label = TRUE) + NoLegend() + ggtitle("Data 2 Ground Truth")
sc2 <- AnCHoR_transfer(sc1, sc2)
p5 <- DimPlot(sc2, label = TRUE) + NoLegend() + ggtitle("AnCHoR Annotation")
p4 | p5
```

<img src="man/figures/README-task2-1.png" alt="" width="100%" />

### Task 3: Spatial domain identification for SRT data

``` r
st <- generate_sim_data(n_clusters = 5, type = "st", seed_counts = 123)
p6 <- SpatialDimPlot(st, pt.size.factor = 6, label = TRUE, label.size = 3) +
  NoLegend() +
  ggtitle("Ground Truth")

st <- AnCHoR_cluster(seu_obj = st, n.clusters = 5,data_type = "st")
p7 <- SpatialDimPlot(st, pt.size.factor = 6, label = TRUE, label.size = 3) +
  NoLegend() +
  ggtitle("AnCHoR Predict")
p8 <- plot_anchor(st, coord_type = "spatial", pt_size = 6) +
  ggtitle("Anchor Label") +
  theme(legend.position = "bottom")
p6 | p7 | p8
```

<img src="man/figures/README-task3-1.png" alt="" width="100%" />
