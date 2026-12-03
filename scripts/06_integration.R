library(Seurat)
control <- readRDS("results/control_normalized.rds")
mutant <- readRDS("results/mutant_normalized.rds")
objects <- list(Control=control, MGAT4B_mutant=mutant)
features <- SelectIntegrationFeatures(object.list=objects, nfeatures=3000)
anchors <- FindIntegrationAnchors(object.list=objects, anchor.features=features, reduction="cca")
integrated <- IntegrateData(anchorset=anchors)
saveRDS(integrated, "results/integrated_seurat.rds")
cat("Integrated cells:", ncol(integrated), "\n")


# --------------------------------------------------
# VALIDATION: CCA integration
# --------------------------------------------------

cat("\nAvailable assays:\n")
print(Assays(integrated))

cat("\nIntegrated object dimensions:\n")
print(dim(integrated))

cat("\nIntegrated assay layers:\n")
print(Layers(integrated[["integrated"]]))

cat("\nCell counts by condition:\n")
print(table(integrated$condition))

cat("\nOriginal RNA assay layers:\n")
print(Layers(integrated[["RNA"]]))

cat("\nIntegration validation completed.\n")