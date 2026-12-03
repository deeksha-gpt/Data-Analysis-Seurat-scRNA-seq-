# Input data setup

Download the original supplementary files for GEO series [GSE278654](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278654). The feature and barcode files are included in this repository. Download the two count matrices and place them here using these exact filenames:

- `control/GSM8552315_con_matrix.mtx.gz`
- `mutant/GSM8552316_m4b_mut_matrix.mtx.gz`

Then return to the project root and run `source("scripts/01_load_data.R")`.
