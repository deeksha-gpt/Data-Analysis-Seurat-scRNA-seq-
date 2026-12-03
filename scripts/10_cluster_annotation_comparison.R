
# ============================================================
# SCRIPT 10: CLUSTER ANNOTATION AND SAMPLE COMPARISON
# Project: MGAT4B zebrafish scRNA-seq analysis
# ============================================================

# 1. Load packages
library(Seurat)
library(ggplot2)
library(dplyr)

# 2. Create output directories
dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# 3. Load integrated Seurat object
integrated <- readRDS("results/integrated_seurat.rds")

cat("\nIntegrated object loaded successfully.\n")
cat("Total cells:", ncol(integrated), "\n")

# 4. Check required metadata
required_columns <- c("seurat_clusters", "sample")

if (!all(required_columns %in% colnames(integrated@meta.data))) {
  stop("Required cluster or sample metadata is missing.")
}

DefaultAssay(integrated) <- "RNA"

# 5. Load top marker genes
marker_file <- "results/top10_cluster_markers.csv"

if (!file.exists(marker_file)) {
  stop("Top marker gene file not found.")
}

top10 <- read.csv(marker_file)

# Summarize the top markers for each cluster
marker_summary <- top10 %>%
  mutate(cluster = as.character(cluster)) %>%
  arrange(as.numeric(cluster), desc(avg_log2FC)) %>%
  group_by(cluster) %>%
  summarise(
    top_markers = paste(gene, collapse = ", "),
    .groups = "drop"
  )

# 6. Define preliminary biological annotations
annotation <- data.frame(
  cluster = as.character(0:18),

  cell_identity = c(
    "Neural-associated",
    "Mixed / unresolved",
    "Mesenchymal / stromal",
    "Glial-associated",
    "ECM-rich stromal",
    "Retinal / neural-associated",
    "Uncharacterized",
    "Pigment-lineage-associated",
    "Hepatic-associated",
    "Fibroblast / ECM-associated",
    "Pigment-associated candidate",
    "Unresolved / stromal-associated",
    "Epithelial-associated",
    "Endothelial",
    "Skeletal muscle",
    "Cartilage / connective tissue",
    "Unresolved",
    "Glial / ependymal-associated candidate",
    "Erythroid"
  ),

  confidence = c(
    "Moderate",
    "Low",
    "High",
    "High",
    "Moderate",
    "High",
    "Low",
    "High",
    "High",
    "Moderate",
    "Moderate",
    "Low",
    "Moderate",
    "High",
    "High",
    "High",
    "Low",
    "Moderate",
    "High"
  ),

  stringsAsFactors = FALSE
)

# 7. Add marker evidence to annotation table
annotation <- annotation %>%
  left_join(marker_summary, by = "cluster")

write.csv(
  annotation,
  "results/cluster_annotation.csv",
  row.names = FALSE
)

cat("\nCluster annotation table saved.\n")
print(annotation)

# 8. Add annotations to Seurat metadata
cluster_lookup <- setNames(
  annotation$cell_identity,
  annotation$cluster
)

integrated$cluster_annotation <- unname(
  cluster_lookup[as.character(integrated$seurat_clusters)]
)

if (any(is.na(integrated$cluster_annotation))) {
  stop("Some clusters could not be matched to annotations.")
}

integrated$cluster_annotation <- factor(
  integrated$cluster_annotation,
  levels = annotation$cell_identity
)

# 9. Generate annotated UMAP
cat("\nGenerating annotated UMAP...\n")

p_umap <- DimPlot(
  integrated,
  reduction = "umap",
  group.by = "cluster_annotation",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  raster = TRUE
) +
  labs(
    title = "Annotated UMAP of MGAT4B zebrafish cells",
    color = "Candidate cell identity"
  ) +
  theme_classic()

ggsave(
  "figures/umap_annotated.png",
  p_umap,
  width = 12,
  height = 8,
  dpi = 300
)

cat("Annotated UMAP saved.\n")

# 10. Calculate cluster abundance in each sample
cat("\nCalculating cluster abundance...\n")

cluster_levels <- as.character(0:18)

sample_levels <- c("Control", "MGAT4B_mutant")

abundance <- as.data.frame(
  table(
    Cluster = factor(
      as.character(integrated$seurat_clusters),
      levels = cluster_levels
    ),
    Sample = factor(
      integrated$sample,
      levels = sample_levels
    )
  )
)

names(abundance)[3] <- "CellCount"

# Calculate percentage of each sample belonging to each cluster
abundance <- abundance %>%
  group_by(Sample) %>%
  mutate(
    PercentOfSample = 100 * CellCount / sum(CellCount)
  ) %>%
  ungroup()

# Add candidate cell identities
abundance$Cluster <- as.character(abundance$Cluster)

abundance <- abundance %>%
  left_join(
    annotation %>%
      select(cluster, cell_identity),
    by = c("Cluster" = "cluster")
  )

write.csv(
  abundance,
  "results/cluster_abundance_by_sample.csv",
  row.names = FALSE
)

cat("Cluster abundance table saved.\n")

# 11. Plot relative cluster abundance by sample
p_abundance <- ggplot(
  abundance,
  aes(
    x = Cluster,
    y = PercentOfSample,
    fill = Sample
  )
) +
  geom_col(
    position = "dodge"
  ) +
  scale_fill_manual(
    values = c(
      "Control" = "#377EB8",
      "MGAT4B_mutant" = "#E41A1C"
    )
  ) +
  labs(
    title = "Cluster abundance across samples",
    x = "Seurat cluster",
    y = "Cells within sample (%)",
    fill = "Sample"
  ) +
  theme_classic()

ggsave(
  "figures/cluster_abundance_comparison.png",
  p_abundance,
  width = 12,
  height = 6,
  dpi = 300
)

cat("Cluster abundance comparison saved.\n")

# 12. Calculate sample composition within each cluster
composition <- as.data.frame(
  table(
    Cluster = factor(
      as.character(integrated$seurat_clusters),
      levels = cluster_levels
    ),
    Sample = factor(
      integrated$sample,
      levels = sample_levels
    )
  )
)

names(composition)[3] <- "CellCount"

composition <- composition %>%
  group_by(Cluster) %>%
  mutate(
    PercentWithinCluster =
      100 * CellCount / sum(CellCount)
  ) %>%
  ungroup()

write.csv(
  composition,
  "results/cluster_sample_comparison.csv",
  row.names = FALSE
)

# 13. Generate sample composition plot
p_composition <- ggplot(
  composition,
  aes(
    x = Cluster,
    y = PercentWithinCluster,
    fill = Sample
  )
) +
  geom_col() +
  scale_fill_manual(
    values = c(
      "Control" = "#377EB8",
      "MGAT4B_mutant" = "#E41A1C"
    )
  ) +
  labs(
    title = "Sample composition within each cluster",
    x = "Seurat cluster",
    y = "Cells within cluster (%)",
    fill = "Sample"
  ) +
  theme_classic()

ggsave(
  "figures/cluster_sample_comparison.png",
  p_composition,
  width = 12,
  height = 6,
  dpi = 300
)

cat("Cluster sample comparison plot saved.\n")

# 14. Examine pigment-lineage-associated markers
cat("\nExamining pigment-lineage-associated markers...\n")

pigment_candidates <- c(
  "opn8b",
  "rab38b",
  "trpm1b",
  "slc24a4a",
  "tyr",
  "bace2",
  "lrmda",
  "gch2",
  "asip2b"
)

available_pigment <- intersect(
  pigment_candidates,
  rownames(integrated)
)

cat("\nAvailable pigment-associated markers:\n")
print(available_pigment)

if (length(available_pigment) > 0) {

  p_pigment <- FeaturePlot(
    integrated,
    features = available_pigment,
    split.by = "sample",
    ncol = 2,
    order = TRUE
  )

  ggsave(
    "figures/pigment_marker_comparison.png",
    p_pigment,
    width = 14,
    height = 10,
    dpi = 300
  )

  cat("Pigment marker comparison saved.\n")
}

# 15. Print final sample and cluster summaries
cat("\nCells per sample:\n")
print(table(integrated$sample))

cat("\nCells per cluster:\n")
print(table(integrated$seurat_clusters))

cat("\nCluster abundance by sample (%):\n")
print(
  abundance %>%
    select(Cluster, Sample, CellCount, PercentOfSample)
)

# 16. Save annotated Seurat object separately
saveRDS(
  integrated,
  "results/integrated_seurat_annotated.rds"
)

cat("\nAnnotated Seurat object saved.\n")

# 17. Completion message
cat("\n============================================\n")
cat("SCRIPT 10 COMPLETED SUCCESSFULLY\n")
cat("============================================\n")

cat("\nGenerated outputs:\n")
cat("- results/cluster_annotation.csv\n")
cat("- results/cluster_abundance_by_sample.csv\n")
cat("- results/cluster_sample_comparison.csv\n")
cat("- results/integrated_seurat_annotated.rds\n")
cat("- figures/umap_annotated.png\n")
cat("- figures/cluster_abundance_comparison.png\n")
cat("- figures/cluster_sample_comparison.png\n")
cat("- figures/pigment_marker_comparison.png (if markers available)\n")
