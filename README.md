# single_cell_analysis

A reproducible single-cell RNA-seq workflow for quality control, normalization, highly variable gene selection, PCA, graph-based clustering, k-means clustering, UMAP/t-SNE visualization, marker discovery, and cell-type annotation.

## Workflow

`10X or matrix input -> cell QC -> library-size normalization -> log transform -> top HVGs -> PCA -> Seurat SNN/Louvain and k-means clustering -> UMAP/t-SNE -> marker genes -> annotation and expression plots`

The workflow combines a standard Seurat analysis path with an explicit PCA/k-means/KNN graph path. This makes the clustering choices visible and allows comparison between graph-based and centroid-based partitions.

## Quick start

```bash
mamba env create -f environment.yml
mamba activate single-cell
Rscript run_single_cell.R --config config.tsv
```

Use `--dry-run` to validate paths and print the selected configuration without loading the expression matrix.

## Input formats

The default input is a 10X directory containing `matrix.mtx`, `barcodes.tsv`, and `features.tsv` or `genes.tsv`:

```text
data/filtered_feature_bc_matrix/
├── barcodes.tsv.gz
├── features.tsv.gz
└── matrix.mtx.gz
```

For a dense or sparse text matrix, set `INPUT_TYPE=matrix` and `INPUT_PATH` to a table with genes in rows and cells in columns. A first column containing gene IDs is expected. Optional cell metadata can be supplied with `METADATA_FILE`; its row names must match cell barcodes.

## Configuration

- `MIN_FEATURES` and `MAX_FEATURES`: per-cell detected gene thresholds
- `MAX_MT_PERCENT`: maximum mitochondrial read percentage
- `N_HVG`: number of variable genes; the default is 5000
- `N_PCS`: number of PCs used for downstream analysis
- `SEURAT_RESOLUTION`: graph-clustering resolution
- `KMEANS_K`: number of k-means clusters
- `KNN_K`: number of nearest neighbors in the explicit igraph visualization
- `MITO_PATTERN`: mitochondrial gene pattern, such as `^MT-` for human or `^mt-` for mouse
- `MARKER_GENES`: comma-separated genes for feature and violin plots

Thresholds are starting points rather than universal quality rules. Review QC distributions before finalizing filters.

## Outputs

- `results/filtered_object.rds`: filtered Seurat object
- `results/seurat_object.rds`: normalized and clustered Seurat object
- `results/qc_violin.png`: QC distributions before filtering
- `results/pca_elbow.png`: PC variance overview
- `results/umap_clusters.png` and `results/tsne_clusters.png`: low-dimensional cluster plots
- `results/kmeans_clusters.png`: PCA-based k-means assignments
- `results/knn_graph.png`: explicit igraph KNN visualization
- `results/markers_all.tsv`: marker genes for graph-based clusters
- `results/markers_kmeans.tsv`: marker genes for k-means clusters
- `results/marker_heatmap.png`: top marker heatmap
- `results/marker_features.pdf`: configured marker-gene expression plots
- `results/cell_metadata.tsv`: QC, cluster, and annotation metadata

## Cell-type annotation

Annotation is based on marker-gene evidence and study context. The pipeline exports marker tables and supports configured marker plots; final cell-type labels should be assigned after reviewing canonical markers, differential expression, and cluster quality. The pipeline does not infer biological identities automatically.

## Repository layout

```text
single_cell_analysis/
├── config.tsv
├── environment.yml
├── run_single_cell.R
├── README.md
└── .gitignore
```
