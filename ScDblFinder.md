This step identifies doublets, or errors in an scRNASeq experiment in which data from two or more cells are marked as from one cell.

## R Set-up: Load Required Packages, Set Working Directory, and Load Seurat Object

If you are continuing directly from the previous step of documentation, then you do not need to load the RDS file. However, include these steps in case you need to start the analysis from a specific point.

```
# Load Packages
library(Seurat)
library(dplyr)
library(ggplot2)
library(cowplot)
library(clustree)
library(scDblFinder)
library(SingleCellExperiment)
library(harmony)

# Set Working Directory
setwd("~/Downloads/Dchs_scRNAseq_082025/5_seurat/")

# Load Seurat Object (Optional)
h5_seurat_integrated <- readRDS(file = "outputs/4_dchs_processed_integrated.rds")
```

### IMPORTANT: Join and Normalize RNA Data Layer

Seurat had an update that resulted in RNA data layer having a different format than before. As a result, the "data" layer is not found in the same place as it was in other layers. Run the following steps to ensure the layers are properly located. This step is **required.**

```
h5_seurat_integrated <- JoinLayers(h5_seurat_integrated, assay = "RNA")
h5_seurat_integrated <- NormalizeData(h5_seurat_integrated, assay = "RNA")
```

## Convert Seurat Object to Single Cell Experiment (SCE) Object

```
DefaultAssay(h5_seurat_integrated) <- "RNA"
h5_seurat_rna <- h5_seurat_integrated
h5_seurat_rna[['SCT']] = NULL
sce <- as.SingleCellExperiment(h5_seurat_rna)
```

## Run ScDblFinder

```
sce <- scDblFinder(sce, samples = "sample")
```

## Obtain Class Counts

```
class_counts <- table(sce@colData@listData[["scDblFinder.class"]])
write.csv(class_counts, file = 'outputs/singlet-doublet_counts.csv')
print(class_counts)
```

## Add Classes to Seurat Object

```
h5_seurat_integrated[['scDblFinder.class']] <- sce@colData@listData[["scDblFinder.class"]]
rm(h5_seurat_rna)
```

## Plot Singlets and Doublets

```
DimPlot(h5_seurat_integrated, group.by = "scDblFinder.class")
ggsave(file = 'outputs/viz_cluster/10_DIMPLOT_doublets.pdf')
```

## Filter Out Doublets

```
h5_seurat_no_dbl <- subset(h5_seurat_integrated, subset = scDblFinder.class == 'singlet')
```

## Rerun Standard Workflow

```
## Run PCA
DefaultAssay(h5_seurat_no_dbl) <- 'integrated'
h5_seurat_no_dbl <- RunPCA(object = h5_seurat_no_dbl,
                           features = NULL,
                           weight.by.var = TRUE,
                           ndims.print = 1:5,
                           nfeatures.print = 30,
                           npcs = 30,
                           reduction.name = "pca")

## Find Neighbors
h5_seurat_no_dbl <- FindNeighbors(object = h5_seurat_no_dbl,
                                  reduction = "pca",
                                  dims = 1:30,
                                  nn.eps = 0.5)

## Find Clusters
umap_resolution <- 0.6
h5_seurat_no_dbl <- FindClusters(object = h5_seurat_no_dbl,
                                 resolution = umap_resolution, 
                                 algorithm = 1,
                                 n.iter = 1000)

## Run UMAP
h5_seurat_no_dbl <- RunUMAP(object = h5_seurat_no_dbl,
                            reduction = "pca",
                            dims = 1:30)

## Plot Dim Plots
### Main Plot
p1 <- DimPlot(object = h5_seurat_no_dbl, reduction = "umap", label = TRUE, pt.size = 0.5) + theme(legend.position="none")
ggsave(file = "outputs/viz_cluster/11_DIMPLOT_labels_filt.pdf")

### Per Sample Plots
p2 <- DimPlot(object = h5_seurat_no_dbl, reduction = "umap", label = FALSE, pt.size = 0.5, split.by="sample")
ggsave(file = "outputs/viz_cluster/12_DIMPLOT_sample_filt.pdf", width = 36)

## Clustering by Sample Proportions
pt <- table(Idents(h5_seurat_no_dbl), h5_seurat_no_dbl$sample)
pt <- as.data.frame(pt)
pt$Var1 <- as.character(pt$Var1)

### Define Palettes
c33 <- c("#FD0D00", "#00FE16", "#2A0DFB", "#FCCBCD", "#FE00E0", "#00FAFB",
         "#ECE500", "#166600", "#F68916", "#224B7C", "#CF0D6A", "#D18BFD",
         "#890D6D", "#5FFCAF", "#723B0D", "#35A2FE", "#C1DCFB", "#D3E6A2",
         "#81CA0D", "#E8B465", "#C600FF", "#F7898D", "#667069", "#FEA4E7",
         "#FF5C53", "#81CDB4", "#4D40B4", "#E949B1", "#7D721C", "#26BCE7",
         "#B000B0", "#901616", "#A687C3")
#swatch(c33)

b1 <- ggplot(pt, aes(x = Var2, y = Freq, fill = Var1)) +
  theme_bw(base_size = 15) +
  geom_col(position = "fill", width = 0.5) +
  xlab("Sample") +
  ylab("Proportion") +
  scale_fill_manual(values = c33) +
  theme(legend.title = element_blank())
ggsave(filename = "outputs/viz_cluster/proportional_bar_chart.pdf")
```

## Checkpoint: Save RDS File

```
# Save Doublet-Filtered RDS
saveRDS(h5_seurat_no_dbl, "outputs/5_dchs_doublet_filtered.rds")
```