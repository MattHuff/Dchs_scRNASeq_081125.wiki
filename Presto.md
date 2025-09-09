Presto identifies markers associated with the individual clusters associated with our data. This is important for the upcoming annotation step, as some clusters will be more difficult to identify than others. This will also be used to add information to the ShinyApp.

## Load Packages, Set Working Directory, and Load RDS

```
# Load Packages
library(Seurat)
library(dplyr)
library(ggplot2)
library(cowplot)
library(presto)
library(ShinyCellPlus)
library(AUCell)
library(Libra)

# Set Working Directory
setwd("~/Downloads/Dchs_scRNAseq_082025/5_seurat/")

# Optional - Load RDS
h5_seurat_no_dbl <- readRDS("outputs/5_dchs_doublet_filtered.rds")
DefaultAssay(h5_seurat_no_dbl) <- "RNA"
```

## Get Clusters

```
h5_seurat_no_dbl$seurat_clusters <- h5_seurat_no_dbl$integrated_snn_res.0.6
```

## Run Presto

```
presto_markers <- wilcoxauc(h5_seurat_no_dbl, "seurat_clusters", seurat_assay = "RNA")

## Write markers to output file:
write.csv(presto_markers, file = "outputs/presto_markers_clusters.csv")

## Get Top 20 markers, write to output file:
top <- top_markers(presto_markers, n = 20)
write.csv(top, file = "outputs/top20_presto_markers_clusters.csv")
```

## Add Markers to Seurat object

```
h5_seurat_no_dbl@misc$markers$presto$all <- presto_markers
h5_seurat_no_dbl@misc$markers$presto$top_20 <- top
```

## Rank Genes

```
h5_seurat_no_dbl@misc$gene_ranks$aucell$all <- AUCell_buildRankings(h5_seurat_no_dbl@assays$SCT@counts)
```

## Checkpoint: Save RDS File

```
saveRDS(h5_seurat_no_dbl, "outputs/6_dchs_clustered_integrated.rds")
```
