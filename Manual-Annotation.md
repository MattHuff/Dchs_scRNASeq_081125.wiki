This approach to annotation can be difficult, and it is ultimately based on your observation of genes expressed in each cluster. I will do my best to explain this step.

## Load Packages, Set Working Directory, and Load RDS

```
# Load Packages
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(clustree)
library(SingleCellExperiment)
library(garnett)
library(gprofiler2)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(patchwork)
library(biocmtools)

# Set Working Directory
setwd("~/Downloads/Dchs_scRNAseq_082025/5_seurat/")

# Optional - Load RDS
h5_seurat_no_dbl <- readRDS("outputs/6_dchs_clustered_integrated.rds")
```

## Make Clusters Factors

The number used here will depend on how many clusters you have in your selected resolution. Please make sure this lines up with what you got for this resolution. If it helps, run something like this:

```
unique(h5_seurat_no_dbl$integrated_snn_res.0.6)
```

And get the highest number from that output. For my analysis, I had 19 clusters, so the levels are listed as 0 through 19. This may differ for you, so please make sure it reflects what is in your results.

```
h5_seurat_no_dbl$integrated_snn_res.0.6 <- factor(x = h5_seurat_no_dbl$integrated_snn_res.0.6, levels = c(0:19))
```

## Manual Annotation

### Dot Plot of Known Markers

First, select a paper that matches both your organism and tissues of interest. For this project, I used [this paper](https://elifesciences.org/articles/80479) (Li et al., 2023) and the Dot Plot in Figure 1B to guide my annotation decisions.

```
m = read.table("~/Downloads/seurat_112930/katy_samples/mouse_heart_markers.txt")
markers = m$V1

DefaultAssay(h5_seurat_no_dbl) <- "RNA"
Idents(h5_seurat_no_dbl) <- "integrated_snn_res.0.6"
DotPlot(h5_seurat_no_dbl, features = markers) +
  RotatedAxis() +
  scale_color_gradient2(low = "blue", mid = "gray", high = "red")
ggsave(filename = 'outputs/viz_markers/DotPlot_LiMarkers.pdf', width = 22, height = 17)
```


Sometimes, you will find that some clusters do not strongly match the cell types described in this paper. [CellMarker 2.0](http://bio-bigdata.hrbmu.edu.cn/CellMarker)'s Heatmap tool, which accepts a comma-separated list of genes, can be helpful for this. By selecting "mouse" for species and "heart" for tissue, you can provide this tool the top 20 markers for each cluster which can assist in decision making. This is by no means reliable, however, as not every gene you provide will be considered a marker, and the website hosting CellMarker is often down. Other Cell Atlas tools, such as Tabula Muris and CellAtlas.io, can also guide decisions. While ChatGPT can be used as well, I would be cautious: for one, decide if you want it to have access to the top 20 clusters before using it. Furthermore, its results can be hamstrung, and I have seen instances in which one cluster resulted in multiple answers.

### Create Annotation List

Once you have identified your cell types, create a list that contains these types. This list must match the numerical order of the clusters, as that will be used to match the annotations to each cluster. Note that, for this analysis, we kept clusters of the same cell type unique from one another to identify DE genes that may be lost if all cells of that type are clustered together.

```
new_cells <- c("type1a",
               "type2",
               "type1b",
               ...
               "type12")
```

This list should be as long as the number of clusters at your resolution (in this case, 19).

### Annotate Celltypes

```
h5_seurat_class <- h5_seurat_no_dbl
h5_seurat_class$manual_celltype <- plyr::mapvalues(h5_seurat_class$integrated_snn_res.0.6, 
                                                   from = 0:19,
                                                   to = manual_cells)
```

## Plot Celltypes in DimPlot

```
### Solo Plot
DimPlot(h5_seurat_class, group.by = "manual_celltype", repel = T, pt.size = 2)
ggsave("outputs/viz_markers/annotated_dimplot_noLabels.pdf", dpi = 300)

### Joint Plot
p1 <- DimPlot(h5_seurat_class, group.by = 'integrated_snn_res.0.6', label = T, repel =T) + NoLegend()
p2 <- DimPlot(h5_seurat_class, group.by = "manual_celltype", label = T, repel = T) + NoLegend()
patchwork::wrap_plots(p1, p2)
ggsave("outputs/viz_markers/joint_dimplot_clustered.pdf", width = 10)
```

## Checkpoint: Save RDS File

```
saveRDS(h5_seurat_class, file = "outputs/7_dchs_classified_integrated.rds")
```