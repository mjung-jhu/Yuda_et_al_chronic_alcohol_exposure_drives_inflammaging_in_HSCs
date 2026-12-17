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


