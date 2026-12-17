# Run with working directory set to the folder containing this script and the Excel files.
# Standalone reanalysis of unfiltered LT-HSC DEGs; run from directory containing Excel files.
# Requires the ORIGINAL 2024.1 mouse MSigDB GMT files in gene_sets/.
# install.packages(c('readxl','dplyr','ggplot2','writexl'))
# BiocManager::install('fgsea')
library(readxl); library(dplyr); library(ggplot2); library(fgsea); library(writexl)
set.seed(20261023)
inputs <- c(OAvsOC='2025-10-29_OAvsOC_LT-HSC_DEG-Wilcox.xlsx',
            OCvsYC='2025-10-29_OCvsYC_LT-HSC_DEG-Wilcox.xlsx',
            YAvsYC='2025-10-29_YAvsYC_LT-HSC_DEG-Wilcox.xlsx')
gmt <- c(Hallmark='mh.all.v2024.1.Mm.symbols.gmt.txt',
         GOBP='m5.go.bp.v2024.1.Mm.symbols.gmt.txt',
         Reactome='m2.cp.reactome.v2024.1.Mm.symbols.gmt.txt')
stopifnot(all(file.exists(inputs)), all(file.exists(file.path('gene_sets',gmt))))
dir.create('fgsea_unfiltered_results',showWarnings=FALSE)
sets <- lapply(file.path('gene_sets',gmt), fgsea::gmtPathways)
for (comp in names(inputs)) {
  deg <- readxl::read_excel(inputs[[comp]])
  stopifnot(all(c('genes','avg_log2FC') %in% names(deg)))
  deg <- deg %>% filter(!is.na(genes),genes!='',is.finite(avg_log2FC)) %>%
    arrange(desc(abs(avg_log2FC))) %>% distinct(genes,.keep_all=TRUE)
  ranks <- setNames(deg$avg_log2FC,deg$genes)
  ranks <- sort(ranks,decreasing=TRUE)
  message(comp,': ',length(ranks),' unique ranked genes')
  for (collection in names(sets)) {
    res <- fgsea::fgseaMultilevel(pathways=sets[[collection]],stats=ranks,
       minSize=5,maxSize=1000,nPermSimple=10000,gseaParam=1,eps=0)
    res$numLeadingEdgeGenes <- lengths(res$leadingEdge)
    res$geneRatio <- res$numLeadingEdgeGenes/res$size
    res$leadingEdgeGenes <- vapply(res$leadingEdge,paste,collapse=';',FUN.VALUE=character(1))
    out <- as.data.frame(res)[,c('pathway','pval','padj','log2err','ES','NES','size','numLeadingEdgeGenes','geneRatio','leadingEdgeGenes')]
    out <- out[order(out$padj),]
    stem <- file.path('fgsea_unfiltered_results',paste(comp,collection,sep='_'))
    writexl::write_xlsx(out,paste0(stem,'_all_pathways.xlsx'))
    selected <- out %>% filter(!is.na(padj),padj<=0.05,abs(NES)>=1.5) %>% arrange(desc(geneRatio))
    writexl::write_xlsx(selected,paste0(stem,'_plot_pathways.xlsx'))
    if(nrow(selected)) {
      top <- head(selected,if(collection=='Reactome') 50 else 17)
      p <- ggplot(top,aes(x=geneRatio,y=reorder(pathway,geneRatio)))+
        geom_point(aes(size=-log10(pmax(padj,.Machine$double.xmin)),color=NES))+
        scale_color_gradient(low='blue',high='red')+theme_minimal()+
        labs(x='Gene Ratio',y='Pathway',color='NES',size='-log10(padj)',
             title=paste(collection,'LT-HSC',comp,'(unfiltered DEG ranks)'))+
        theme(axis.text.x=element_text(angle=45,hjust=1))
      ggsave(paste0(stem,'_dotplot.pdf'),p,width=8,height=max(6,min(12,nrow(top)*0.28+2)))
    }
  }
}


set.seed(123)

fgsea_test <- fgseaMultilevel(
  pathways = hallmark,
  stats = ranks,
  minSize = 5,
  maxSize = 1000,
  nPermSimple = 10000,
  gseaParam = 1
)

# Examine results
dim(fgsea_test)

fgsea_test[, .(pathway, NES, pval, padj)]

saveRDS(
  fgsea_test,
  "fgsea_unfiltered_results/YAvsYC_Hallmark_test.rds"
)

list.files("fgsea_unfiltered_results")

library(dplyr)
library(ggplot2)
library(openxlsx)

# Calculate Gene Ratio
fgsea_test <- fgsea_test %>%
  mutate(
    numLeadingEdgeGenes = lengths(leadingEdge),
    geneRatio = numLeadingEdgeGenes / size
  )

# Export complete results
export <- as.data.frame(fgsea_test)
export$leadingEdge <- vapply(
  export$leadingEdge,
  paste,
  collapse = ", ",
  FUN.VALUE = character(1)
)

write.xlsx(
  export,
  "fgsea_unfiltered_results/YAvsYC_Hallmark_fgsea.xlsx"
)

# Select significant pathways
plot_data <- fgsea_test %>%
  filter(padj < 0.05, abs(NES) > 1.5) %>%
  arrange(desc(geneRatio))

# Generate dot plot
p <- ggplot(
  plot_data,
  aes(
    x = geneRatio,
    y = reorder(gsub("^HALLMARK_", "", pathway), geneRatio)
  )
) +
  geom_point(aes(color = NES, size = -log10(padj))) +
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0
  ) +
  labs(
    title = "YA vs YC — Hallmark GSEA",
    x = "Gene Ratio",
    y = NULL,
    size = "-log10(adjusted p)",
    color = "NES"
  ) +
  theme_bw(base_size = 12)


print(p)

ggsave(
  "fgsea_unfiltered_results/YAvsYC_Hallmark_GeneRatio.pdf",
  p,
  width = 9,
  height = 6
)


library(fgsea)
library(readxl)
library(dplyr)
library(ggplot2)
library(openxlsx)

dir.create("fgsea_unfiltered_results", showWarnings = FALSE)

# Input DEG files
deg_files <- c(
  OAvsOC = "2025-10-29_OAvsOC_LT-HSC_DEG-Wilcox.xlsx",
  OCvsYC = "2025-10-29_OCvsYC_LT-HSC_DEG-Wilcox.xlsx",
  YAvsYC = "2025-10-29_YAvsYC_LT-HSC_DEG-Wilcox.xlsx"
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

###plotting all 3 gene sets together
library(readxl)
library(dplyr)
library(ggplot2)
library(openxlsx)

outdir <- "fgsea_unfiltered_results"
figdir <- file.path(outdir, "selected_figures")
dir.create(figdir, showWarnings = FALSE)

# Read significant pathways from the unfiltered results
read_gsea <- function(comp, collection) {
  
  file <- file.path(
    outdir,
    paste0(comp, "_", collection, "_fgsea.xlsx")
  )
  
  read_excel(file) %>%
    filter(
      !is.na(padj),
      padj <= 0.05,
      abs(NES) >= 1.5
    ) %>%
    arrange(padj)
}

# Short labels for plotting only
shorten_pathway <- function(pathway) {
  
  label <- gsub("^HALLMARK_", "H: ", pathway)
  label <- gsub("^GOBP_", "BP: ", label)
  label <- gsub("^REACTOME_", "R: ", label)
  label <- gsub("_", " ", label)
  
  label
}

make_selected_plot <- function(comp,
                               max_hallmark = Inf,
                               max_gobp = Inf,
                               max_reactome = Inf) {
  
  hallmark <- read_gsea(comp, "Hallmark") %>%
    slice_head(n = min(nrow(.), max_hallmark))
  
  gobp <- read_gsea(comp, "GO_BP") %>%
    slice_head(n = min(nrow(.), max_gobp))
  
  reactome <- read_gsea(comp, "Reactome") %>%
    slice_head(n = min(nrow(.), max_reactome))
  
  selected <- bind_rows(hallmark, gobp, reactome) %>%
    mutate(
      pathway_label = shorten_pathway(pathway)
    ) %>%
    arrange(desc(geneRatio))
  
  cat(
    comp, ":",
    nrow(hallmark), "Hallmark,",
    nrow(gobp), "GO BP,",
    nrow(reactome), "Reactome\n"
  )
  
  # Export the exact pathways displayed
  write.xlsx(
    selected,
    file.path(figdir, paste0(comp, "_selected_pathways.xlsx"))
  )
  
  p <- ggplot(
    selected,
    aes(
      x = geneRatio,
      y = reorder(pathway_label, geneRatio)
    )
  ) +
    geom_point(
      aes(size = -log10(padj), color = NES)
    ) +
    scale_color_gradient(
      low = "blue",
      high = "red"
    ) +
    labs(
      title = paste("LT-HSC", comp, "GSEA"),
      x = "Gene Ratio",
      y = NULL,
      color = "NES",
      size = "-log10(padj)"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 9),
      plot.title = element_text(face = "bold"),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.8
      )
    )
  
  ggsave(
    file.path(figdir, paste0(comp, "_selected_GSEA.pdf")),
    plot = p,
    width = 10,
    height = max(5, nrow(selected) * 0.28 + 1.5),
    limitsize = FALSE
  )
  
  return(p)
}

# Manuscript figure 1: YA vs YC
p_YA <- make_selected_plot(
  "YAvsYC",
  max_hallmark = Inf,
  max_gobp = 10,
  max_reactome = 10
)

# Manuscript figure 2: OA vs OC
p_OA <- make_selected_plot(
  "OAvsOC",
  max_hallmark = Inf,
  max_gobp = 10,
  max_reactome = 20
)

# Additional exploratory figure: OC vs YC
p_OC <- make_selected_plot(
  "OCvsYC",
  max_hallmark = Inf,
  max_gobp = 10,
  max_reactome = 10
)

print(p_YA)
print(p_OA)
print(p_OC)


library(readxl)
library(dplyr)

collections <- c("Hallmark", "GO_BP", "Reactome")

all_YA <- bind_rows(lapply(collections, function(collection) {
  
  read_excel(
    paste0(
      "fgsea_unfiltered_results/YAvsYC_",
      collection, "_fgsea.xlsx"
    )
  ) %>%
    mutate(collection = collection)
  
}))

# Count significant positive and negative pathways
all_YA %>%
  filter(!is.na(padj), padj <= 0.05) %>%
  summarise(
    positive_NES = sum(NES >= 1.5, na.rm = TRUE),
    negative_NES = sum(NES <= -1.5, na.rm = TRUE),
    negative_significant_any_NES = sum(NES < 0, na.rm = TRUE)
  )
all_YA %>%
  filter(!is.na(padj), padj <= 0.05) %>%
  summarise(
    positive_NES = sum(NES >= 1.5, na.rm = TRUE),
    negative_NES = sum(NES <= -1.5, na.rm = TRUE),
    negative_significant_any_NES = sum(NES < 0, na.rm = TRUE)
  ) %>%
  print(width = Inf)
