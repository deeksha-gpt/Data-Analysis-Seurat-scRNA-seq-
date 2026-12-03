
# ============================================================
# SCRIPT 09: MARKER VISUALIZATION AND SAMPLE COMPOSITION
# Project: MGAT4B zebrafish scRNA-seq analysis
# ============================================================

# 1. Load required packages
library(Seurat)
library(ggplot2)
library(dplyr)

# 2. Create output directories
dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

# 3. Load integrated Seurat object
integrated <- readRDS("results/integrated_seurat.rds")

cat("\nIntegrated object loaded successfully.\n")
cat("Total cells:", ncol(integrated), "\n")

# 4. Set RNA assay for gene expression visualization
DefaultAssay(integrated) <- "RNA"

# 5. Define candidate developmental and pigment-lineage markers
candidate <- c(
  "mitfa",
  "tfap2a",
  "twist1a",
  "foxd3",
  "crestin",
  "aox5",
  "pnp4a",
  "tyrp1",
  "tyr",
  "slc24a4a",
  "opn8b",
  "rab38b",
  "trpm1b",
  "pdgfrb",
  "cthrc1a"
)

# 6. Identify genes present in the dataset
available <- intersect(candidate, rownames(integrated))

cat("\nCandidate markers available:\n")
print(available)

if (length(available) == 0) {
  stop("None of the candidate marker genes were found.")
}

# 7. Generate known-marker DotPlot
cat("\nGenerating known-marker DotPlot...\n")

p <- DotPlot(
  integrated,
  features = available,
  group.by = "seurat_clusters"
) +
  RotatedAxis() +
  theme(legend.position = "none") +
  labs(
    title = "Expression of candidate developmental and pigment-lineage markers",
    caption = "Dot size represents the percentage of expressing cells; dot colour represents scaled average expression."
  )

ggsave(
  "figures/known_marker_dotplot.png",
  p,
  width = 12,
  height = 6,
  dpi = 300
)

cat("Known-marker DotPlot saved.\n")

# 8. Generate FeaturePlots for the first six available markers
cat("\nGenerating marker FeaturePlots...\n")

selected_features <- available[
  seq_len(min(6, length(available)))
]

p2 <- FeaturePlot(
  integrated,
  features = selected_features,
  ncol = 3
) & theme(legend.position = "none")

ggsave(
  "figures/known_marker_featureplots.png",
  p2,
  width = 12,
  height = 8,
  dpi = 300
)

cat("Known-marker FeaturePlots saved.\n")

# 9. Check sample metadata
if (!all(c("sample", "seurat_clusters") %in%
         colnames(integrated@meta.data))) {
  stop("Required sample or cluster metadata is missing.")
}

# 10. Calculate sample composition within each cluster
cat("\nCalculating sample composition...\n")

counts <- as.data.frame(
  table(
    Cluster = integrated$seurat_clusters,
    Sample = integrated$sample
  )
)

names(counts)[3] <- "CellCount"

counts <- counts %>%
  group_by(Cluster) %>%
  mutate(
    PercentWithinCluster =
      100 * CellCount / sum(CellCount)
  ) %>%
  ungroup()

# 11. Save sample composition table
write.csv(
  counts,
  "results/cluster_sample_composition.csv",
  row.names = FALSE
)

cat("Cluster sample composition table saved.\n")

# 12. Generate sample composition plot
p3 <- ggplot(
  counts,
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
    x = "Cluster",
    y = "Cells within cluster (%)",
    caption = "Blue: Control | Red: MGAT4B mutant"
  ) +
  theme_classic() +
  theme(legend.position = "none")

ggsave(
  "figures/cluster_sample_composition.png",
  p3,
  width = 10,
  height = 6,
  dpi = 300
)

cat("Cluster sample composition plot saved.\n")

# 13. Print sample and cluster cell counts
cat("\nCells per sample:\n")
print(table(integrated$sample))

cat("\nCells per cluster and sample:\n")
print(table(
  integrated$seurat_clusters,
  integrated$sample
))

# 14. Completion message
cat("\n============================================\n")
cat("SCRIPT 09 COMPLETED SUCCESSFULLY\n")
cat("============================================\n")
