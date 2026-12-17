# Run from GSEA/; manuscript-oriented nine-analysis block from bundled original.
library(fgsea)
library(readxl)
library(dplyr)
library(ggplot2)
library(openxlsx)

dir.create("fgsea_unfiltered_results", showWarnings = FALSE)

# Input DEG files
deg_files <- c(
  OAvsOC = "input_data/2025-10-29_OAvsOC_LT-HSC_DEG-Wilcox.xlsx",
  OCvsYC = "input_data/2025-10-29_OCvsYC_LT-HSC_DEG-Wilcox.xlsx",
  YAvsYC = "input_data/2025-10-29_YAvsYC_LT-HSC_DEG-Wilcox.xlsx"
)

# Three gene-set collections
gmt_files <- c(
  Hallmark = "gene_sets/mh.all.v2024.1.Mm.symbols.gmt.txt",
  GO_BP = "gene_sets/m5.go.bp.v2024.1.Mm.symbols.gmt.txt",
  Reactome = "gene_sets/m2.cp.reactome.v2024.1.Mm.symbols.gmt.txt"
)

# Load gene sets
gene_sets <- lapply(gmt_files, fgsea::gmtPathways)

# Function to prepare unfiltered ranked genes
make_ranks <- function(file) {
  deg <- readxl::read_excel(file)
  
  deg <- deg %>%
    filter(
      !is.na(genes),
      genes != "",
      !is.na(avg_log2FC),
      is.finite(avg_log2FC)
    ) %>%
    arrange(desc(abs(avg_log2FC))) %>%
    distinct(genes, .keep_all = TRUE)
  
  ranks <- setNames(deg$avg_log2FC, deg$genes)
  
  sort(ranks, decreasing = TRUE)
}
# Run all nine analyses
for (comp in names(deg_files)) {
  
  ranks <- make_ranks(deg_files[[comp]])
  cat("\n", comp, ":", length(ranks), "ranked genes\n")
  
  for (collection in names(gene_sets)) {
    
    cat("Running:", comp, collection, "\n")
    
    set.seed(123)
    
    res <- fgsea::fgseaMultilevel(
      pathways = gene_sets[[collection]],
      stats = ranks,
      minSize = 5,
      maxSize = 1000,
      nPermSimple = 10000,
      gseaParam = 1
    )
    
    res <- res %>%
      mutate(
        numLeadingEdgeGenes = lengths(leadingEdge),
        geneRatio = numLeadingEdgeGenes / size
      )
    
    # Export full results
    export <- as.data.frame(res)
    export$leadingEdge <- vapply(
      export$leadingEdge,
      paste,
      collapse = ", ",
      FUN.VALUE = character(1)
    )
    
    prefix <- paste0(comp, "_", collection)
    
    openxlsx::write.xlsx(
      export,
      file.path(
        "fgsea_unfiltered_results",
        paste0(prefix, "_fgsea.xlsx")
      )
    )
    
    # Significant pathways
    plot_data <- res %>%
      filter(
        !is.na(padj),
        padj < 0.05,
        abs(NES) > 1.5
      ) %>%
      mutate(
        pathway_label = gsub(
          "_", " ",
          gsub("^HALLMARK_", "", pathway)
        )
      ) %>%
      arrange(desc(geneRatio))
    
    if (nrow(plot_data) == 0) {
      cat("No significant pathways:", prefix, "\n")
      next
    }
    
    p <- ggplot(
      plot_data,
      aes(
        x = geneRatio,
        y = reorder(pathway_label, geneRatio)
      )
    ) +
      geom_point(
        aes(color = NES, size = -log10(padj))
      ) +
      scale_color_gradient2(
        low = "blue",
        mid = "white",
        high = "red",
        midpoint = 0
      ) +
      labs(
        title = paste(comp, "—", collection, "GSEA"),
        x = "Gene Ratio",
        y = NULL,
        size = "-log10(adjusted p)",
        color = "NES"
      ) +
      theme_bw(base_size = 12)
    
    # Save PDF
    ggsave(
      filename = file.path(
        "fgsea_unfiltered_results",
        paste0(prefix, "_GeneRatio.pdf")
      ),
      plot = p,
      width = 10,
      height = max(6, min(16, nrow(plot_data) * 0.28)),
      limitsize = FALSE
    )
    
    cat("Saved:", prefix, "\n")
  }
}

cat("\nAll analyses completed.\n")

writeLines(capture.output(sessionInfo()), file.path("fgsea_unfiltered_results", "sessionInfo.txt"))
