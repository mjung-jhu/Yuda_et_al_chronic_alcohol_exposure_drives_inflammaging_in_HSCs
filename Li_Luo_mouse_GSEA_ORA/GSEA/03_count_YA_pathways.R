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

all_YA %>%
  filter(!is.na(padj), padj <= 0.05) %>%
  summarise(
    positive_NES = sum(NES >= 1.5, na.rm = TRUE),
    negative_NES = sum(NES <= -1.5, na.rm = TRUE),
    negative_significant_any_NES = sum(NES < 0, na.rm = TRUE)
  ) %>%
  print(width = Inf)
