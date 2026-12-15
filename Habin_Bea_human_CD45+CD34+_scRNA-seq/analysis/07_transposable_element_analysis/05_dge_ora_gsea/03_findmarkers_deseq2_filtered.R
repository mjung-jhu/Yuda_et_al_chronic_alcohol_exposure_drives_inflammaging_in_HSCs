# Load libraries
library(Seurat)
library(ggplot2)
library(ggsci)
library(dplyr)
library(openxlsx)
library(clusterProfiler)
library(msigdbr)
library(enrichplot)
library(svglite)

# Load annotated data
NBSGW.annotated <- readRDS(file = "../../../data/processed/scTE/NBSGW.annotated.factored.scTE.rds")

# Get all categories from MSigDB
human.CGP <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP") %>% dplyr::select(gs_name, gene_symbol)
human.BIOCARTA <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:BIOCARTA") %>% dplyr::select(gs_name, gene_symbol)
human.KEGG <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>% dplyr::select(gs_name, gene_symbol)
human.PID <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:PID") %>% dplyr::select(gs_name, gene_symbol)
human.REACTOME <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>% dplyr::select(gs_name, gene_symbol)
human.WIKIPATHWAYS <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:WIKIPATHWAYS") %>% dplyr::select(gs_name, gene_symbol)
# human.MIRDB <- msigdbr(species = "Homo sapiens", category = "C3", subcategory = "MIR:MIRDB") %>% dplyr::select(gs_name, gene_symbol)
# human.MIR_Legacy <- msigdbr(species = "Homo sapiens", category = "C3", subcategory = "MIR:MIR_Legacy") %>% dplyr::select(gs_name, gene_symbol)
# human.GTRD <- msigdbr(species = "Homo sapiens", category = "C3", subcategory = "TFT:GTRD") %>% dplyr::select(gs_name, gene_symbol)
# human.TFT_Legacy <- msigdbr(species = "Homo sapiens", category = "C3", subcategory = "TFT:TFT_Legacy") %>% dplyr::select(gs_name, gene_symbol)
# human.CGN <- msigdbr(species = "Homo sapiens", category = "C4", subcategory = "CGN") %>% dplyr::select(gs_name, gene_symbol)
# human.CM <- msigdbr(species = "Homo sapiens", category = "C4", subcategory = "CM") %>% dplyr::select(gs_name, gene_symbol)
human.BP <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>% dplyr::select(gs_name, gene_symbol)
# human.CC <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:CC") %>% dplyr::select(gs_name, gene_symbol)
# human.MF <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:MF") %>% dplyr::select(gs_name, gene_symbol)
# human.HPO <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "HPO") %>% dplyr::select(gs_name, gene_symbol)
# human.C6 <- msigdbr(species = "Homo sapiens", category = "C6") %>% dplyr::select(gs_name, gene_symbol)
# human.IMMUNESIGDB <- msigdbr(species = "Homo sapiens", category = "C7", subcategory = "IMMUNESIGDB") %>% dplyr::select(gs_name, gene_symbol)
# human.VAX <- msigdbr(species = "Homo sapiens", category = "C7", subcategory = "VAX") %>% dplyr::select(gs_name, gene_symbol)
# human.C8 <- msigdbr(species = "Homo sapiens", category = "C8") %>% dplyr::select(gs_name, gene_symbol)
human.H <- msigdbr(species = "Homo sapiens", category = "H") %>% dplyr::select(gs_name, gene_symbol)

# Create a list of categories
categories <- list(
  CGP = human.CGP,
  BIOCARTA = human.BIOCARTA,
  KEGG = human.KEGG,
  PID = human.PID,
  REACTOME = human.REACTOME,
  WIKIPATHWAYS = human.WIKIPATHWAYS,
  # MIRDB = human.MIRDB,
  # MIR_Legacy = human.MIR_Legacy,
  # GTRD = human.GTRD,
  # TFT_Legacy = human.TFT_Legacy,
  # CGN = human.CGN,
  # CM = human.CM,
  BP = human.BP,
  # CC = human.CC,
  # MF = human.MF,
  # HPO = human.HPO,
  # C6 = human.C6,
  # IMMUNESIGDB = human.IMMUNESIGDB,
  # VAX = human.VAX,
  # C8 = human.C8,
  H = human.H
)

# Pseudobulk the cells based on donor-condition-celltype
NBSGW.annotated <- AggregateExpression(NBSGW.annotated, assays = "RNA", return.seurat = TRUE, group.by = c("condition", "orig.ident", "cell_type"))
tail(Cells(NBSGW.annotated))

# Set idents
NBSGW.annotated$celltype_condition <- paste(NBSGW.annotated$cell_type, NBSGW.annotated$condition, sep = "_")
Idents(NBSGW.annotated) <- "celltype_condition"

# Function to sanitize and truncate file names
sanitize_filename <- function(filename, max_length = 205) {
  sanitized <- gsub("[^a-zA-Z0-9]", "_", filename)
  if (nchar(sanitized) > max_length) {
    sanitized <- substr(sanitized, 1, max_length)
  }
  return(sanitized)
}

# FindMarkers
# Get the list of unique cell types
cell_types <- unique(NBSGW.annotated$cell_type)

# Loop through each cell type
for (celltype in cell_types) {
  NBSGW.findmarkers <- FindMarkers(NBSGW.annotated, ident.1 = paste0(celltype, "_Alcohol"), ident.2 = paste0(celltype, "_Control"), logfc.threshold = 0, min.pct = 1, test.use = "DESeq2")
  
  # Create the directory if it doesn't exist
  dir.create(paste0("./03_findmarkers_deseq2_filtered_xlsx"), showWarnings = FALSE)
  
  # Save the results to an xlsx file
  write.xlsx(NBSGW.findmarkers, file = paste0("./03_findmarkers_deseq2_filtered_xlsx/findmarkers_deseq2_filtered_", celltype, ".xlsx"), rowNames = TRUE)
  
  # Prepare input to GSEA
  geneList <- NBSGW.findmarkers$avg_log2FC
  names(geneList) <- as.character(rownames(NBSGW.findmarkers))
  geneList <- sort(geneList, decreasing = TRUE)
  
  # Iterate over each dataframe and perform GSEA
  for (gs_cat in names(categories)) {
    TERM2GENE <- categories[[gs_cat]]
    msigdb_gsea <- GSEA(geneList, TERM2GENE = TERM2GENE, pvalueCutoff = 1)
    
    # Check if the GSEA result is empty
    if (length(msigdb_gsea$ID) == 0) {
      next  # Continue to the next iteration if there are no results
    }
    
    # Create the directory if it doesn't exist
    dir.create(paste0("./03_gsea_deseq2/", celltype, "/", gs_cat, "/png"), recursive = TRUE, showWarnings = FALSE)
    
    # Save the results to an xlsx file
    write.xlsx(as.data.frame(msigdb_gsea@result), paste0("./03_gsea_deseq2/", celltype, "/", gs_cat, "/MSigDB_", gs_cat, "_GSEA_", celltype, ".xlsx"))
    
    # Check if the GSEA result is empty
    sig_count <- msigdb_gsea@result$pvalue[msigdb_gsea@result$p.adjust < 0.05]
    if (length(sig_count) == 0) {
      next  # Continue to the next iteration if there are no results
    }
    
    for (i in seq_along(sig_count)) {
      p <- gseaplot2(msigdb_gsea, geneSetID = i, title = msigdb_gsea$Description[i], base_size = 14)
      sanitized_description <- sanitize_filename(msigdb_gsea$Description[i], max_length = 40)
      ggsave(paste0("./03_gsea_deseq2/", celltype, "/", gs_cat, "/png/", celltype, "_", sanitized_description, ".png"), plot = p, width = 8, height = 7)
    }
  }
}

# Set idents
Idents(NBSGW.annotated) <- "condition"

# FindMarkers for all cell types
NBSGW.findmarkers <- FindMarkers(NBSGW.annotated, ident.1 = "Alcohol", ident.2 = "Control", logfc.threshold = 0, min.pct = 1, test.use = "DESeq2")

write.xlsx(NBSGW.findmarkers, file = paste0("./03_findmarkers_deseq2_filtered_xlsx/findmarkers_deseq2_filtered_", "all cell types", ".xlsx"), rowNames = TRUE)

# Iterate over each dataframe and perform GSEA
for (gs_cat in names(categories)) {
  TERM2GENE <- categories[[gs_cat]]
  msigdb_gsea <- GSEA(geneList, TERM2GENE = TERM2GENE, pvalueCutoff = 1)
  
  # Create the directory if it doesn't exist
  dir.create(paste0("./03_gsea_deseq2/", "all cells", "/", gs_cat, "/png"), recursive = TRUE, showWarnings = FALSE)
  
  # Save the results to an xlsx file
  write.xlsx(as.data.frame(msigdb_gsea@result), paste0("./03_gsea_deseq2/", "all cells", "/", gs_cat, "/MSigDB_", gs_cat, "_GSEA_", "all cells", ".xlsx"))
  
  # Check if the GSEA result is empty
  sig_count <- msigdb_gsea@result$pvalue[msigdb_gsea@result$p.adjust < 0.05]
  if (length(sig_count) == 0) {
    next  # Continue to the next iteration if there are no results
  }
  
  for (i in seq_along(sig_count)) {
    p <- gseaplot2(msigdb_gsea, geneSetID = i, title = msigdb_gsea$Description[i], base_size = 14)
    sanitized_description <- sanitize_filename(msigdb_gsea$Description[i], max_length = 40)
    ggsave(paste0("./03_gsea_deseq2/", "all cells", "/", gs_cat, "/png/", "all cells", "_", sanitized_description, ".png"), plot = p, width = 8, height = 7)
  }
}

