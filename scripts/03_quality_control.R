library(Seurat); library(ggplot2); library(patchwork)
dir.create("figures", showWarnings=FALSE)
control <- readRDS("results/control_seurat_raw.rds")
mutant <- readRDS("results/mutant_seurat_raw.rds")
control[["percent.mt"]] <- PercentageFeatureSet(control, pattern="^mt-")
mutant[["percent.mt"]] <- PercentageFeatureSet(mutant, pattern="^mt-")
p1 <- VlnPlot(control, features=c("nFeature_RNA","nCount_RNA","percent.mt"), ncol=3)
p2 <- VlnPlot(mutant, features=c("nFeature_RNA","nCount_RNA","percent.mt"), ncol=3)
ggsave("figures/qc_control_before_filtering.png", p1, width=12, height=4, dpi=300)
ggsave("figures/qc_mutant_before_filtering.png", p2, width=12, height=4, dpi=300)
write.csv(control@meta.data, "results/control_qc_metadata.csv")
write.csv(mutant@meta.data, "results/mutant_qc_metadata.csv")
saveRDS(control, "results/control_seurat_qc.rds"); saveRDS(mutant, "results/mutant_seurat_qc.rds")


# --------------------------------------------------
# QC VALIDATION: Mitochondrial percentage summaries
# --------------------------------------------------

cat("\nControl mitochondrial percentage:\n")
print(summary(control$percent.mt))

cat("\nMutant mitochondrial percentage:\n")
print(summary(mutant$percent.mt))

# Inspect first six cells
head(control$percent.mt)
head(mutant$percent.mt)
