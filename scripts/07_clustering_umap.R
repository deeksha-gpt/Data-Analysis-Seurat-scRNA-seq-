library(Seurat); library(ggplot2)
dir.create("figures", showWarnings=FALSE)
integrated <- readRDS("results/integrated_seurat.rds")

# Set a seed to improve reproducibility of stochastic steps
set.seed(1234)
DefaultAssay(integrated) <- "integrated"
integrated <- ScaleData(integrated, verbose=FALSE)
integrated <- RunPCA(integrated, npcs=30, verbose=FALSE)
integrated <- FindNeighbors(integrated, dims=1:20)
integrated <- FindClusters(integrated, resolution=0.4)
integrated <- RunUMAP(integrated, dims=1:20)
p1 <- DimPlot(integrated, reduction="umap", label=TRUE) + ggtitle("UMAP by cluster")
p2 <- DimPlot(integrated, reduction="umap", group.by="sample") + ggtitle("UMAP by sample")
ggsave("figures/umap_clusters.png", p1, width=8, height=6, dpi=300)
ggsave("figures/umap_samples.png", p2, width=8, height=6, dpi=300)
saveRDS(integrated, "results/integrated_seurat.rds")
