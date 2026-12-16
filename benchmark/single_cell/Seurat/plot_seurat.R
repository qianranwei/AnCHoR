library(Seurat)
library(ggplot2)

directory <- "DATASETS"
dataset <- list.files(directory)
plot_dir <- "results/compare/Seurat/umap"
dir.create(plot_dir)

dataname <- dataset[6]
for(dataname in dataset) {
  message(dataname)
  sc <- readRDS(file.path(directory,dataname,"seurat_obj_with_scimpute.rds"))
  DefaultAssay(sc) <- "RNA"
  
  Idents(sc) <- readRDS(paste0("results/compare/Seurat/",dataname,"_labele.rds"))
  p <- DimPlot(sc)
  ggsave(filename = paste0(plot_dir,"/",dataname,"_label.pdf"),plot = p,width = 6,height = 5)
}