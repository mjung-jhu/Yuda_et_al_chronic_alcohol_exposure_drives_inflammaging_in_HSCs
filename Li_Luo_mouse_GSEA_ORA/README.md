# Li Luo — mouse GSEA, ORA and TE annotation

Contributor module for the Alcohol Aging study. This folder is intended to be placed inside the PI's main repository, not used as a separate repository. It begins with supplied differential-expression tables and precomputed TE/enhancer annotations; upstream single-cell analysis and genomic intersection commands were not provided.

## Requirements

R >= 4.1 (recommended). Install packages in R:

```r
install.packages(c("readxl", "dplyr", "ggplot2", "writexl", "openxlsx", "msigdbr", "BiocManager"))
BiocManager::install("fgsea")
```

Original R/package versions were not supplied. Run each module from its own directory. Inputs are unchanged from the supplied files; `input_manifest.tsv` records dimensions and SHA256 checksums. XLSX row counts exclude headers; TSV counts include all rows.

## GSEA — LT-HSC

```sh
cd GSEA
Rscript 01_run_fgsea.R
Rscript 02_selected_pathway_plots.R
Rscript 03_count_YA_pathways.R
```

The primary workflow is the nine-analysis block from the longer bundled script, selected because its filenames match the supplied manuscript plotting block and archived outputs. Comparisons: OAvsOC, OCvsYC, YAvsYC. Uses mouse MSigDB v2024.1 Hallmark, GO BP and Reactome GMTs; other supplied collections are retained but not used. Ranks are signed avg_log2FC, removing missing/nonfinite values and retaining the highest absolute fold change for duplicate symbols. No DEG significance prefilter. fgseaMultilevel uses minSize 5, maxSize 1000, nPermSimple 10000, gseaParam 1, seed 123 per run, default eps. Individual plots use padj < 0.05 and abs(NES) > 1.5; selected plots use inclusive cutoffs, ordered by padj before selecting terms. YA and OC selected plots retain all Hallmark plus up to 10 GO BP and 10 Reactome; OA retains all Hallmark plus 10 GO BP and 20 Reactome. Output in `fgsea_unfiltered_results/`.

`04_alternative_fgsea.R` is an independent alternative (seed 20261023 once, eps=0, inclusive thresholds, top 17 or 50 Reactome by gene ratio). Run separately, outputs in `fgsea_alternative_results/`. Explicit names were restored to its list of pathways to avoid silently skipping the loop. Do not mix results of these variants. The standalone Hallmark test in the bundled original references an undefined `hallmark` object and is retained only in the archive; the nine-analysis block is self-contained.

## ORA — TE-enhancer nearest genes

```sh
cd ORA
Rscript 01_run_ora.R input_data/hsc1_alcohol_TE_enhancer_nearest_gene.tsv "" 0.25 TRUE results/HSC1_alcohol_FDR025 compact
Rscript 01_run_ora.R input_data/hsc2_alcohol_TE_enhancer_nearest_gene.tsv "" 0.25 TRUE results/HSC2_alcohol_FDR025 compact
Rscript 01_run_ora.R input_data/hsc2_alcohol_TE_enhancer_nearest_gene.tsv "" 0.05 TRUE results/HSC2_alcohol_FDR005 legacy
Rscript 01_run_ora.R input_data/hsc2_TE_enhancer_nearest_gene.tsv "" 0.25 TRUE results/HSC2_TE_FDR025 legacy
```

Arguments: input, optional background (empty string = original default), FDR threshold, KEGG inclusion TRUE/FALSE, output directory, combined plot style (compact/wrapped/legacy/wide/none). `none` suppresses combined output only. These commands illustrate the supplied scripts' settings, not verified manuscript assignments. Headerless nearest-gene tables have 27 fields; gene symbol is extracted from field 24 before the pipe. Original hypergeometric right-tail test, pathway sizes 5–1000, BH correction within each collection including zero-hit pathways, and annotated universe across selected collections are retained. Individual plots show up to 20 significant terms; combined plots show all passing GO BP, Reactome, Hallmark terms, excluding KEGG. Formatting variants are approximated; exact historical styles remain archived. Output folders are distinct to prevent overwrites. Empty outputs now retain headers and significance labels are threshold-neutral. Session info and available MSigDB version are logged.

**Important:** ORA uses `msigdbr` mouse-native collections, not the GSEA 2024.1 GMTs. Actual historical database release is unknown; exact numerical reproduction requires matching it. KEGG legacy is preferred when available, otherwise another available KEGG subcollection is used, or KEGG is skipped. Including KEGG can change the universe. The historical default background is all genes annotated in selected collections; this is exploratory. For inference relative to all eligible TE peaks, provide nearest genes of all eligible peaks annotated by the same pipeline as the second argument. That background is not explicitly identified among the supplied files; do not substitute a subset without confirmation. The original scripts recommend all 1,013 TE peaks for the relevant comparison. FDR 0.25 is exploratory; distinguish from 0.05 in reporting.

`TE_enhancer_overlap/` contains supplied sorted and unsorted intermediate files, retained for provenance. The original bedtools intersection/closest commands and reference BED files were not supplied. No upstream processing is reconstructed here.

## TE family annotation

```sh
cd TE_annotation
Rscript 01_make_TE_family_GMT.R /path/to/rmsk.txt mouse_TE_byFamily.gmt
```

The supplied GMT is included. The raw RepeatMasker table (approximately 445 MiB) is intentionally excluded from the GitHub package because it exceeds GitHub's normal individual file size limit. Obtain the mm10 rmsk table from UCSC (https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/rmsk.txt.gz), decompress, and compare with `rmsk_source.txt` if exact provenance matters. The original conversion excludes specified non-TE classes, groups distinct repName values by repFamily and excludes sets with fewer than 10 members. These sets contain TE names, not gene symbols; they are not used by the supplied GSEA or ORA workflows.



