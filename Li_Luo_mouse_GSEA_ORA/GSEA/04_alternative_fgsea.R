# Standalone reanalysis of unfiltered LT-HSC DEGs; run from GSEA/.
# Requires the ORIGINAL 2024.1 mouse MSigDB GMT files in gene_sets/.
# install.packages(c('readxl','dplyr','ggplot2','writexl'))
# BiocManager::install('fgsea')
library(readxl); library(dplyr); library(ggplot2); library(fgsea); library(writexl)
set.seed(20261023)
inputs <- c(OAvsOC='input_data/2025-10-29_OAvsOC_LT-HSC_DEG-Wilcox.xlsx',
            OCvsYC='input_data/2025-10-29_OCvsYC_LT-HSC_DEG-Wilcox.xlsx',
            YAvsYC='input_data/2025-10-29_YAvsYC_LT-HSC_DEG-Wilcox.xlsx')
gmt <- c(Hallmark='mh.all.v2024.1.Mm.symbols.gmt.txt',
         GOBP='m5.go.bp.v2024.1.Mm.symbols.gmt.txt',
         Reactome='m2.cp.reactome.v2024.1.Mm.symbols.gmt.txt')
stopifnot(all(file.exists(inputs)), all(file.exists(file.path('gene_sets',gmt))))
dir.create('fgsea_alternative_results',showWarnings=FALSE)
sets <- setNames(lapply(file.path('gene_sets',gmt), fgsea::gmtPathways), names(gmt))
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
    stem <- file.path('fgsea_alternative_results',paste(comp,collection,sep='_'))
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
