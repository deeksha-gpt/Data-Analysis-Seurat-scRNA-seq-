library(Seurat)
control <- CreateSeuratObject(readRDS("results/control_counts.rds"), project="Control", min.cells=3)
mutant <- CreateSeuratObject(readRDS("results/mutant_counts.rds"), project="MGAT4B_mutant", min.cells=3)
control$sample <- control$condition <- "Control"
mutant$sample <- mutant$condition <- "MGAT4B_mutant"
control <- RenameCells(control, add.cell.id="Control")
mutant <- RenameCells(mutant, add.cell.id="MGAT4B_mutant")
saveRDS(control, "results/control_seurat_raw.rds")
saveRDS(mutant, "results/mutant_seurat_raw.rds")
print(control); print(mutant)
