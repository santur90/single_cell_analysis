#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(igraph)
  library(RANN)
})

args <- commandArgs(trailingOnly = TRUE)
config_path <- "config.tsv"
dry_run <- FALSE
index <- 1
while (index <= length(args)) {
  if (args[[index]] == "--config") {
    config_path <- args[[index + 1]]
    index <- index + 2
  } else if (args[[index]] == "--dry-run") {
    dry_run <- TRUE
    index <- index + 1
  } else if (args[[index]] %in% c("--help", "-h")) {
    cat("Usage: Rscript run_single_cell.R [--config config.tsv] [--dry-run]\n")
    quit(save = "no", status = 0)
  } else {
    stop("Unknown argument: ", args[[index]])
  }
}

read_config <- function(path) {
  if (!file.exists(path)) stop("Configuration file not found: ", path)
  table <- read.delim(path, header = FALSE, comment.char = "#", stringsAsFactors = FALSE)
  values <- setNames(table$V2, table$V1)
  values
}

cfg <- read_config(config_path)
get_value <- function(key) {
  value <- unname(cfg[[key]])
  if (is.null(value) || is.na(value)) stop("Missing configuration key: ", key)
  value
}
get_optional <- function(key) {
  value <- get_value(key)
  if (identical(value, "NONE")) "" else value
}

input_type <- get_value("INPUT_TYPE")
input_path <- get_value("INPUT_PATH")
metadata_file <- get_optional("METADATA_FILE")
outdir <- get_value("OUTDIR")
project <- get_value("PROJECT")
min_cells <- as.numeric(get_value("MIN_CELLS_PER_GENE"))
min_features <- as.numeric(get_value("MIN_FEATURES"))
max_features <- as.numeric(get_value("MAX_FEATURES"))
max_mt <- as.numeric(get_value("MAX_MT_PERCENT"))
n_hvg <- as.numeric(get_value("N_HVG"))
n_pcs <- as.numeric(get_value("N_PCS"))
resolution <- as.numeric(get_value("SEURAT_RESOLUTION"))
kmeans_k <- as.numeric(get_value("KMEANS_K"))
knn_k <- as.numeric(get_value("KNN_K"))
mito_pattern <- get_value("MITO_PATTERN")
marker_genes <- trimws(strsplit(get_value("MARKER_GENES"), ",", fixed = TRUE)[[1]])
seed <- as.numeric(get_value("SEED"))

cat("Project:", project, "\n")
cat("Input:", input_type, input_path, "\n")
cat("Output:", outdir, "\n")
cat("QC thresholds:", min_features, max_features, max_mt, "\n")
cat("HVGs/PCs:", n_hvg, n_pcs, "\n")
if (dry_run) quit(save = "no", status = 0)

if (!dir.exists(input_path) && input_type == "10x") stop("10X directory not found: ", input_path)
if (!file.exists(input_path) && input_type == "matrix") stop("Matrix file not found: ", input_path)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)

if (input_type == "10x") {
  counts <- Read10X(data.dir = input_path)
  if (is.list(counts)) counts <- counts[[1]]
  object <- CreateSeuratObject(counts = counts, project = project, min.cells = min_cells, min.features = min_features)
} else if (input_type == "matrix") {
  matrix_data <- read.delim(input_path, row.names = 1, check.names = FALSE)
  object <- CreateSeuratObject(counts = as.matrix(matrix_data), project = project, min.cells = min_cells, min.features = min_features)
} else {
  stop("INPUT_TYPE must be 10x or matrix")
}

if (nzchar(metadata_file)) {
  metadata <- read.delim(metadata_file, row.names = 1, check.names = FALSE)
  common_cells <- intersect(colnames(object), rownames(metadata))
  if (length(common_cells) < 2) stop("Metadata does not match cell barcodes")
  object <- subset(object, cells = common_cells)
  object <- AddMetaData(object, metadata = metadata[common_cells, , drop = FALSE])
}

object[["percent.mt"]] <- PercentageFeatureSet(object, pattern = mito_pattern)
png(file.path(outdir, "qc_violin.png"), width = 1600, height = 800, res = 160)
print(VlnPlot(object, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3))
dev.off()
object <- subset(object, subset = nFeature_RNA >= min_features & nFeature_RNA <= max_features & percent.mt <= max_mt)
saveRDS(object, file.path(outdir, "filtered_object.rds"))

object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)
object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = n_hvg)
object <- ScaleData(object, features = VariableFeatures(object), verbose = FALSE)
object <- RunPCA(object, features = VariableFeatures(object), npcs = n_pcs, verbose = FALSE)
png(file.path(outdir, "pca_elbow.png"), width = 1000, height = 800, res = 150)
print(ElbowPlot(object, ndims = n_pcs))
dev.off()

object <- FindNeighbors(object, dims = seq_len(n_pcs))
object <- FindClusters(object, resolution = resolution, random.seed = seed)
object <- RunUMAP(object, dims = seq_len(n_pcs), seed.use = seed)
object <- RunTSNE(object, dims = seq_len(n_pcs), seed.use = seed)
png(file.path(outdir, "umap_clusters.png"), width = 1200, height = 1000, res = 160)
print(DimPlot(object, reduction = "umap", label = TRUE))
dev.off()
png(file.path(outdir, "tsne_clusters.png"), width = 1200, height = 1000, res = 160)
print(DimPlot(object, reduction = "tsne", label = TRUE))
dev.off()

pca_scores <- Embeddings(object, "pca")[, seq_len(n_pcs), drop = FALSE]
kmeans_result <- kmeans(pca_scores, centers = kmeans_k, nstart = 25)
object$kmeans_cluster <- factor(kmeans_result$cluster)
kmeans_plot <- data.frame(PC1 = pca_scores[, 1], PC2 = pca_scores[, 2], cluster = object$kmeans_cluster)
png(file.path(outdir, "kmeans_clusters.png"), width = 1200, height = 1000, res = 160)
print(ggplot(kmeans_plot, aes(PC1, PC2, color = cluster)) + geom_point(size = 0.5) + theme_classic() + ggtitle("PCA k-means clusters"))
dev.off()

knn <- nn2(pca_scores, k = knn_k + 1)$nn.idx[, -1, drop = FALSE]
edges <- do.call(rbind, lapply(seq_len(nrow(knn)), function(cell) cbind(cell, knn[cell, ])))
graph <- graph_from_edgelist(as.matrix(edges), directed = FALSE)
V(graph)$cluster <- as.character(object$seurat_clusters[as.integer(V(graph)$name)])
png(file.path(outdir, "knn_graph.png"), width = 1400, height = 1200, res = 160)
set.seed(seed)
plot(graph, layout = layout_with_fr(graph), vertex.size = 1, vertex.label = NA, vertex.frame.color = NA, vertex.color = as.factor(V(graph)$cluster), edge.width = 0.2, main = paste0("KNN graph: ", knn_k, " neighbors"))
dev.off()

markers <- FindAllMarkers(object, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(markers, file.path(outdir, "markers_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
kmeans_markers <- do.call(rbind, lapply(levels(object$kmeans_cluster), function(cluster) {
  cells_a <- colnames(object)[object$kmeans_cluster == cluster]
  cells_b <- colnames(object)[object$kmeans_cluster != cluster]
  result <- FindMarkers(object, ident.1 = cells_a, ident.2 = cells_b, group.by = "kmeans_cluster", only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
  result$cluster <- cluster
  result$gene <- rownames(result)
  result
}))
write.table(kmeans_markers, file.path(outdir, "markers_kmeans.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

top_markers <- unique(head(markers[order(markers$cluster, -markers$avg_log2FC), "gene"], 10 * length(unique(markers$cluster))))
top_markers <- intersect(top_markers, rownames(object))
if (length(top_markers) > 0) {
  png(file.path(outdir, "marker_heatmap.png"), width = 1600, height = 1400, res = 160)
  print(DoHeatmap(object, features = top_markers) + NoLegend())
  dev.off()
}
marker_genes <- intersect(marker_genes, rownames(object))
if (length(marker_genes) > 0) {
  pdf(file.path(outdir, "marker_features.pdf"), width = 10, height = 8)
  print(VlnPlot(object, features = marker_genes, ncol = 3, pt.size = 0))
  print(FeaturePlot(object, features = marker_genes, ncol = 3))
  dev.off()
}
write.table(object@meta.data, file.path(outdir, "cell_metadata.tsv"), sep = "\t", quote = FALSE, col.names = NA)
saveRDS(object, file.path(outdir, "seurat_object.rds"))
cat("Analysis complete. Results written to", outdir, "\n")
