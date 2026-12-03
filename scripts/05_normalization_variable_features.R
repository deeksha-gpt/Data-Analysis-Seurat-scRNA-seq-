library(Seurat)
control <- readRDS("results/control_filtered.rds")
mutant <- readRDS("results/mutant_filtered.rds")
control <- NormalizeData(control, normalization.method="LogNormalize", scale.factor=10000, verbose=FALSE)
mutant <- NormalizeData(mutant, normalization.method="LogNormalize", scale.factor=10000, verbose=FALSE)
control <- FindVariableFeatures(control, selection.method="vst", nfeatures=2000, verbose=FALSE)
mutant <- FindVariableFeatures(mutant, selection.method="vst", nfeatures=2000, verbose=FALSE)
saveRDS(control, "results/control_normalized.rds"); saveRDS(mutant, "results/mutant_normalized.rds")

# --------------------------------------------------
# VALIDATION: Normalization and variable features
# --------------------------------------------------

cat("\nControl RNA layers:\n")
print(Layers(control[["RNA"]]))

cat("\nMutant RNA layers:\n")
print(Layers(mutant[["RNA"]]))

cat("\nNumber of variable features:\n")
cat("Control:", length(VariableFeatures(control)), "\n")
cat("Mutant:", length(VariableFeatures(mutant)), "\n")

cat("\nNormalized data dimensions:\n")
cat("Control:\n")
print(dim(GetAssayData(control, assay = "RNA", layer = "data")))

cat("Mutant:\n")
print(dim(GetAssayData(mutant, assay = "RNA", layer = "data")))