# Load necessary libraries
library(Seurat)
library(ggplot2)
library(ggsci)
library(dplyr)
library(foreach)
library(doParallel)

# Load annotated data
NBSGW.annotated <- readRDS(file = "../../data/processed/NBSGW.053123.annotated.factored.rds")

# Register a parallel backend
numCores <- 30
registerDoParallel(cores = numCores)

# Visualize violin plot with all cell types
# Extract the count matrix
count_matrix <- LayerData(NBSGW.annotated, assay = "RNA", layer = "data")

# Identify genes that do not have all zero values across all cells
non_zero_genes <- rowSums(count_matrix > 0) > 0

# Extract gene names
genes <- rownames(count_matrix)[non_zero_genes]

# Create the directory if it doesn't exist
dir.create("./05_vlnplot_053123/all cells/png", recursive = TRUE, showWarnings = FALSE)

# Plot each gene using parallel processing
foreach(gene = genes, .packages = c('ggplot2', 'ggsci', 'Seurat')) %dopar% {
  p <- VlnPlot(NBSGW.annotated, features = gene, split.by = "condition", pt.size = 0) +
    scale_fill_d3(palette = "category20")
  sanitized_gene <- gsub("[^a-zA-Z0-9]", "_", gene)
  ggsave(paste0("./05_vlnplot_053123/all cells/png/053123_all cells_", sanitized_gene, ".png"), plot = p, width = 15, height = 6)
}

# Visualize violin plot of each cell type
# Get the list of unique cell types
cell_types <- unique(NBSGW.annotated$cell_type)

# Loop through each cell type and generate the plot
for (celltype in cell_types) {
  NBSGW.subset <- subset(NBSGW.annotated, subset = cell_type == celltype)

  # Extract the count matrix
  count_matrix <- LayerData(NBSGW.subset, assay = "RNA", layer = "data")

  # Identify genes that do not have all zero values across all cells
  non_zero_genes <- rowSums(count_matrix > 0) > 0

  # Extract gene names
  genes <- rownames(count_matrix)[non_zero_genes]

  # Create the directory if it doesn't exist
  dir.create(paste0("./05_vlnplot_053123/", celltype, "/png"), recursive = TRUE, showWarnings = FALSE)

  foreach(gene = genes, .packages = c('ggplot2', 'ggsci', 'Seurat')) %dopar% {
    p <- VlnPlot(NBSGW.subset, features = gene, split.by = "condition", pt.size = 0) +
      scale_fill_d3(palette = "category20")
    sanitized_gene <- gsub("[^a-zA-Z0-9]", "_", gene)
    ggsave(paste0("./05_vlnplot_053123/", celltype, "/png/053123_", celltype, "_", sanitized_gene, ".png"), plot = p, width = 4, height = 6)
  }
}

# Stop the cluster after all parallel processing is done
stopImplicitCluster()

