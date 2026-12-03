library(Seurat)
dir.create("results", showWarnings=FALSE)
paths <- c(
 control_mtx="data/control/GSM8552315_con_matrix.mtx.gz",
 control_features="data/control/GSM8552315_con_features.tsv.gz",
 control_barcodes="data/control/GSM8552315_con_barcodes.tsv.gz",
 mutant_mtx="data/mutant/GSM8552316_m4b_mut_matrix.mtx.gz",
 mutant_features="data/mutant/GSM8552316_m4b_mut_features.tsv.gz",
 mutant_barcodes="data/mutant/GSM8552316_m4b_mut_barcodes.tsv.gz")
missing <- paths[!file.exists(paths)]
if(length(missing)) stop("Missing files; check README and actual GEO filenames:\n", paste(missing, collapse="\n"))
control_counts <- ReadMtx(
  mtx = paths["control_mtx"],
  cells = paths["control_barcodes"],
  features = paths["control_features"],
  feature.column = 2
)
mutant_counts <- ReadMtx(
  mtx = paths["mutant_mtx"],
  cells = paths["mutant_barcodes"],
  features = paths["mutant_features"],
  feature.column = 2
)
saveRDS(control_counts, "results/control_counts.rds")
saveRDS(mutant_counts, "results/mutant_counts.rds")
print(dim(control_counts)); print(dim(mutant_counts))
