
# ============================================================
# SCRIPT 08: IDENTIFICATION OF CLUSTER MARKER GENES
# Project: MGAT4B zebrafish scRNA-seq analysis
# ============================================================

# 1. Load required packages
library(Seurat)
library(dplyr)

# 2. Define project paths
input_file <- "results/integrated_seurat.rds"

marker_file <- "results/cluster_markers.csv"
top10_file  <- "results/top10_cluster_markers.csv"

# 3. Check input file
if (!file.exists(input_file)) {
  stop("Integrated Seurat object not found: ", input_file)
}

# 4. Load integrated Seurat object
integrated <- readRDS(input_file)

cat("\nIntegrated object loaded successfully.\n")
cat("Cells:", ncol(integrated), "\n")

# 5. Join sample-specific RNA layers
# Required for differential expression in Seurat v5

integrated <- JoinLayers(
  integrated,
  assay = "RNA"
)

# 6. Set original RNA assay for marker identification
DefaultAssay(integrated) <- "RNA"

# 7. Set cluster identities
if ("seurat_clusters" %in% colnames(integrated@meta.data)) {
  Idents(integrated) <- "seurat_clusters"
} else {
  stop("seurat_clusters metadata column is missing.")
}

cat("\nRNA assay layers after joining:\n")
print(Layers(integrated[["RNA"]]))

cat("\nNumber of clusters:\n")
print(length(unique(Idents(integrated))))

# 8. Identify positive marker genes for each cluster
cat("\nIdentifying cluster marker genes...\n")

markers <- FindAllMarkers(
  object = integrated,
  assay = "RNA",
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

# 9. Check marker results
if (nrow(markers) == 0) {
  stop(
    "No marker genes identified. ",
    "Check RNA expression layers and marker detection settings."
  )
}

cat("\nMarker identification completed.\n")
cat("Total marker genes identified:", nrow(markers), "\n")

cat("\nMarkers identified per cluster:\n")
print(table(markers$cluster))

# 10. Save complete marker results
write.csv(
  markers,
  marker_file,
  row.names = FALSE
)

cat("\nComplete marker table saved to:", marker_file, "\n")

# 11. Identify top 10 markers per cluster
# Supports both Seurat v5 and older fold-change column names

fc_column <- if ("avg_log2FC" %in% colnames(markers)) {
  "avg_log2FC"
} else if ("avg_logFC" %in% colnames(markers)) {
  "avg_logFC"
} else {
  stop("Could not identify the fold-change column.")
}

top10_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(
    order_by = .data[[fc_column]],
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()

# 12. Save top 10 marker genes per cluster
write.csv(
  top10_markers,
  top10_file,
  row.names = FALSE
)

cat("\nTop 10 marker table saved to:", top10_file, "\n")

# 13. Save the joined object for subsequent analysis
saveRDS(
  integrated,
  input_file
)

cat("\nJoined Seurat object saved successfully.\n")

cat("\n================================================\n")
cat("SCRIPT 08 COMPLETED SUCCESSFULLY\n")
cat("================================================\n")
