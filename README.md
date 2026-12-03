# MGAT4B Zebrafish scRNA-seq Analysis

An exploratory Seurat-based reanalysis of publicly available single-cell RNA-sequencing data from zebrafish control and *Mgat4b* mutant samples (GEO accession **GSE278654**).

The workflow covers data import, quality control, filtering, normalization, CCA-based integration, dimensionality reduction, clustering, marker identification, tentative cluster annotation, and descriptive comparison of cell-cluster representation between the two samples.

## Project structure

```text
MGAT4B_scRNA_Seurat_GitHub/
├── README.md
├── .gitignore
├── MGAT4B_scRNA.Rproj
├── data/
│   ├── control/                 # feature/barcode metadata; download count matrix separately
│   └── mutant/                  # feature/barcode metadata; download count matrix separately
├── scripts/
│   ├── 01_load_data.R
│   ├── 02_create_seurat_objects.R
│   ├── 03_quality_control.R
│   ├── 04_filter_qc.R
│   ├── 05_normalization_variable_features.R
│   ├── 06_integration.R
│   ├── 07_clustering_umap.R
│   ├── 08_find_cluster_markers.R
│   ├── 09_visualize_markers_composition.R
│   └── 10_cluster_annotation_comparison.R
├── figures/                     # QC, UMAP, marker and composition plots
└── results/                     # curated CSV outputs; intermediate RDS files are regenerated
```

## Data

- GEO series: [GSE278654](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278654)
- Control sample: **GSM8552315**
- *Mgat4b* mutant sample: **GSM8552316**
- Cells were obtained from 36 hpf mitfa:GFP-positive, FACS-sorted zebrafish cells, as described in the source study.

The feature and barcode metadata files are included under `data/`. The two compressed count matrices are not included because the mutant matrix exceeds GitHub's 25 MB browser-upload limit. Download the original GEO supplementary files from [GSE278654](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278654) and place the matrices at these exact paths before running Script 01:

- `data/control/GSM8552315_con_matrix.mtx.gz`
- `data/mutant/GSM8552316_m4b_mut_matrix.mtx.gz`

Keep the original compressed filenames. The scripts expect these paths. This keeps the repository smaller while preserving reproducibility from the original public inputs.

## Workflow

Run the scripts in numerical order from the project root (the directory containing `MGAT4B_scRNA.Rproj`). Each script writes intermediate objects or final outputs to `results/` and plots to `figures/`.

| Script | Purpose |
|---|---|
| `01_load_data.R` | Read the GEO count matrices |
| `02_create_seurat_objects.R` | Create separate Control and mutant Seurat objects |
| `03_quality_control.R` | Calculate QC metrics and generate pre-filtering QC plots |
| `04_filter_qc.R` | Apply cell-quality filters |
| `05_normalization_variable_features.R` | Log-normalize data and identify variable features |
| `06_integration.R` | Integrate samples using Seurat CCA |
| `07_clustering_umap.R` | Scale, run PCA, construct the neighbour graph, cluster and run UMAP |
| `08_find_cluster_markers.R` | Join RNA layers and identify positive cluster markers |
| `09_visualize_markers_composition.R` | Plot selected marker genes and sample composition |
| `10_cluster_annotation_comparison.R` | Add tentative cluster labels and generate descriptive sample comparisons |

Example command in the R console:

```r
source("scripts/01_load_data.R")
```

Continue with scripts `02` through `10` in order. The intermediate `.rds` files required by later scripts are created automatically and are intentionally excluded from this GitHub repository to avoid committing large derived objects.

## Main analysis settings

- Seurat object creation: `min.cells = 3`
- Cell filtering: `nFeature_RNA >= 200` and `percent.mt < 10`
- Normalization: `LogNormalize`, scale factor `10,000`
- Variable features: 2,000 per sample
- Integration: CCA, up to 3,000 selected integration features
- PCA and neighbour graph: first 20 dimensions used for clustering/UMAP
- Clustering resolution: `0.4`
- Cluster markers: positive markers, Wilcoxon test, `min.pct = 0.25`, `logfc.threshold = 0.25`

A random seed is set in the clustering/UMAP script to improve repeatability of stochastic steps. Results can still vary across software versions and computational environments.

## Selected outputs

Figures include QC plots, cluster and sample UMAPs, candidate-marker DotPlot/FeaturePlots, annotated UMAP, cluster-abundance comparisons, and pigment-associated marker comparisons.

CSV outputs include:
- `cluster_markers.csv` and `top10_cluster_markers.csv`
- `cluster_annotation.csv`
- `cluster_abundance_by_sample.csv`
- `cluster_sample_comparison.csv` and `cluster_sample_composition.csv`
- Control and mutant QC metadata tables

Cluster labels are **candidate annotations** based on marker expression and should not be interpreted as definitive cell identities. In particular, pigment-lineage-associated clusters are described cautiously.

## Key Visualizations

### Annotated UMAP

![Annotated UMAP](figures/umap_annotated.png)

### Cluster Abundance Comparison

![Cluster Abundance](figures/cluster_abundance_comparison.png)

### Cluster Sample Composition

![Sample Composition](figures/cluster_sample_comparison.png)

### Pigment Marker Comparison

![Pigment Markers](figures/pigment_marker_comparison.png)


## Software

The workflow was run with R 4.6.1 and Seurat 5.6.0. Required R packages:

- `Seurat`
- `ggplot2`
- `patchwork`
- `dplyr`

Install them in R if needed:

```r
install.packages(c("Seurat", "ggplot2", "patchwork", "dplyr"))
```

For best reproducibility, record the R and package versions used in your own environment. The exact versions of dependencies may affect results.

## Important interpretation and limitations

- This dataset contains **one sample per condition** (one Control and one *Mgat4b* mutant sample). Cells are not independent biological replicates.
- Comparisons of cluster proportions and cell counts are descriptive. No condition-level inferential statistical testing is performed, and no statistical significance is claimed.
- Cluster identities are preliminary marker-based annotations, not a definitive cell atlas.
- This repository presents an exploratory reanalysis of the selected public data and does not claim to reproduce every analysis or conclusion of the source publication.
- GO/pathway enrichment is not part of this final workflow. GO-related files or outputs are therefore not required to run the scripts in this repository.

## Source publication

Sharma et al. (2025), *Mgat4b-mediated selective N-glycosylation regulates melanocyte development and melanoma progression*. The associated single-cell dataset is available through GEO accession GSE278654.
