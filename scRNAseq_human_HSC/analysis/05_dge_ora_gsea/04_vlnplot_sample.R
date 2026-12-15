# Load necessary libraries
library(Seurat)
library(ggplot2)
library(ggsci)
library(dplyr)
library(foreach)
library(doParallel)

# Load annotated data
NBSGW.annotated <- readRDS(file = "../../data/processed/NBSGW.annotated.factored.rds")

# Register a parallel backend
numCores <- 30
registerDoParallel(cores = numCores)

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
  dir.create(paste0("./04_vlnplot/", celltype, "_sample/png"), recursive = TRUE, showWarnings = FALSE)

  foreach(gene = genes, .packages = c('ggplot2', 'ggsci', 'Seurat')) %dopar% {
    p <- VlnPlot(NBSGW.subset, features = gene, split.by = "orig.ident", pt.size = 0) +
      scale_fill_d3(palette = "category20")
    sanitized_gene <- gsub("[^a-zA-Z0-9]", "_", gene)
    ggsave(paste0("./04_vlnplot/", celltype, "_sample/png/", celltype, "_sample_", sanitized_gene, ".png"), plot = p, width = 9, height = 6)
  }
}

# Stop the cluster after all parallel processing is done
stopImplicitCluster()

