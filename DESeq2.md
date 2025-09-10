When working with more than 2 samples per condition, run a Pseudobulk analysis to reduce individual cell variance.

## Load Packages, Set Working Directory, and Load RDS

```
# Load Packages
library(Seurat)
library(dplyr)
library(Libra)
library(MAST)
library(openxlsx)
library(tidyverse)
library(ggrepel)
library(ggplot2)
library(ggpubr)
library(cowplot)
library(EnhancedVolcano)
library(patchwork)
library(DESeq2)

# Set Working Directory
setwd("~/Downloads/Dchs_scRNAseq_082025/5_seurat/")

# Optional - Load RDS
h5_seurat_class <- readRDS("outputs/7_dchs_classified_integrated.rds")
```

## Define Co-Variables

### Batch

```
h5_seurat_class@meta.data <- h5_seurat_class@meta.data |>
  dplyr::mutate(replicate = dplyr::case_when(sample %in% c("1", "2", "5", "7", "9", "10") ~ "1",
                                             sample %in% c("3", "4", "6", "8", "11", "12") ~ "2",
                                             .default = "NA"))
```

### Sex

```
h5_seurat_class@meta.data <- h5_seurat_class@meta.data |>
  dplyr::mutate(sex = dplyr::case_when(sample %in% c("1", "6", "8") ~ "F",
                                       sample %in% c("2", "3", "4", "5", "7", "9", "10", "11", "12") ~ "M",
                                       .default = "NA"))
```

## Confirm Cell Counts

```
cell_counts <- h5_seurat_class@meta.data %>%
  group_by(condition, sample) %>%
  dplyr::summarize(cell_count = n())
```

## Prepare Output Directory

```
de_path <- "outputs/de_out"
if(!dir.exists(de_path)){dir.create(de_path,recursive = T)}
```

## Pseudobulk Analysis

```
## Count Aggregation to Sample Level
cnt <- AggregateExpression(h5_seurat_class,
                           group.by = c("manual_celltype", "sample"),
                           slot = "counts",
                           assays = "RNA",
                           return.seurat = FALSE)

cts <- cnt$RNA
cts.t <- t(cts)
splitrow <- gsub("_.*","",rownames(cts.t))
cts.split <- split.data.frame(cts.t, f = (splitrow))
cts.split.mod <- lapply(cts.split,function(x){
  rownames(x) <- gsub('.*_(.*)', '\\1', rownames(x))
  t(x)
})

get_sample_ids <- function(x){
  cts.split.mod[[x]] %>%
    colnames()
}
kids <- purrr::set_names(levels(as.factor(h5_seurat_class$sample)))
de_samples <- map(1:length(cts.split.mod), get_sample_ids) %>%
  unlist()

samples_list <- map(1:length(cts.split.mod), get_sample_ids)
get_cluster_ids <- function(x){
  rep(names(cts.split.mod)[x],
      each = length(samples_list[[x]]))
}
de_cluster_ids <- map(1:length(cts.split.mod), get_cluster_ids) %>%
  unlist()

h5_seurat_class$genotype <- paste0(h5_seurat_class$condition, h5_seurat_class$sample)
sids <- purrr::set_names(levels(as.factor(h5_seurat_class$sample)))

ns <- length(sids)
m <- match(sids,h5_seurat_class$sample)

n_cells <- as.numeric(table(h5_seurat_class$sample))
ei <- data.frame(h5_seurat_class@meta.data[m, ],
                 n_cells, row.names = NULL) %>%
  dplyr::select("condition", "sample", "n_cells",
                'replicate', 'sex', 'genotype')

gg_df <- data.frame(clusterID = de_cluster_ids,
                    sample = de_samples)
gg_df <- left_join(gg_df, ei[, c("sample", "condition", "n_cells",
                                 'replicate', 'sex', 'genotype')])
metadata <- gg_df %>%
  dplyr::select(clusterID,sample,condition,n_cells,replicate,sex,genotype)
write.table(metadata, 'outputs/Pseudobulk_Meta_finalrun.txt', 
            sep="\t", quote = F, row.names = T)

clusters <- levels(as.factor(metadata$clusterID))
metadata$scaled_cells <- scale(metadata$n_cells)
```

### Create DE Visualization Directory

```
dviz_path <- "outputs/de_out/viz_de"
if(!dir.exists(dviz_path)){dir.create(dviz_path,recursive = T)}
```

### Build Function

```
PseudobulkAnalysis <- function(c, ko = NULL, wt = NULL, overwrite = TRUE, PCA = FALSE, overallHeatMap = FALSE,
                               dispEst = FALSE, scatter = FALSE,
                               expHeatMap = FALSE, volcano = FALSE) {
  cur_celltype = clusters[[c]]
  print(cur_celltype)
  
  cur_metadata <- metadata[which(metadata$clusterID == cur_celltype), ]
  
  if (is.null(ko) || is.null(wt)) {
    stop("Please provide both 'ko' and 'wt' condition levels for comparison.")
  }
  
  if (!ko %in% unique(cur_metadata$condition) || 
      !wt %in% unique(cur_metadata$condition)) {
    stop("One or both of the conditions are not in the condition factor.")
  }
  
  cur_metadata <- cur_metadata[cur_metadata$condition %in% c(ko, wt), ]
  
  rownames(cur_metadata) <- cur_metadata$sample
  
  counts <- data.matrix(cts.split.mod[[clusters[c]]])
  
  cur_counts <- data.frame(counts[, which(colnames(counts) %in% rownames(cur_metadata))])
  colnames(cur_counts) <- rownames(cur_metadata)
  
  cur_dds <- DESeqDataSetFromMatrix(cur_counts,
                                    colData = cur_metadata,
                                    design = ~ replicate + sex + scaled_cells + condition)
  
  cur_rld <- rlog(cur_dds, blind = TRUE)
  if(!dir.exists(paste0(dviz_path, "/PCA"))){dir.create(paste0(dviz_path, "/PCA"),recursive = T)}
  if (PCA) {
    pca <- DESeq2::plotPCA(cur_rld, intgroup = "condition")
    pdf(paste0("outputs/de_out/viz_de/PCA/PseudoBulk_PCA_", cur_celltype, "_", ko, "_", wt, ".pdf"))
    print(pca + geom_label(aes(label = name)))
    dev.off()
  }
  
  if(!dir.exists(paste0(dviz_path, "/Heatmaps_SampleComparisons"))){dir.create(paste0(dviz_path, "/Heatmaps_SampleComparisons"),recursive = T)}
  if (overallHeatMap) {
    cur_rld_mat <- assay(cur_rld)
    cur_rld_cor <- cor(cur_rld_mat)
    pdf(paste0("outputs/de_out/viz_de/Heatmaps_SampleComparisons/PseudoBulk_Heatmap_", cur_celltype, "_", ko, "_", wt, ".pdf"))
    print(pheatmap::pheatmap(cur_rld_cor, annotation = cur_metadata[, c("condition"), drop=F]))
    dev.off()
  }
  
  cur_dds <- DESeq(cur_dds)
  if(!dir.exists(paste0(dviz_path, "/DispEsts"))){dir.create(paste0(dviz_path, "/DispEsts"),recursive = T)}
  if (dispEst) {
    pdf(paste0("outputs/de_out/viz_de/DispEsts/PseudoBulk_DispEst_", cur_celltype, "_", ko, "_", wt, ".pdf"))
    print(plotDispEsts(cur_dds))
    dev.off()
  }
  
  ## Define Contrast
  
  cur_contrast <- c("condition", 
                    ko,
                    wt)
  
  ## Calculate Significance
  
  cur_res <- results(cur_dds,
                     contrast = cur_contrast,
                     alpha = 0.05)
  #cur_res <- lfcShrink(cur_dds,
  #                     contrast = cur_contrast,
  #                     res = cur_res)
  
  ## Get All Genes
  
  cur_res_tbl <- cur_res %>%
    data.frame() %>%
    rownames_to_column(var="gene") %>%
    as_tibble()
  if(!dir.exists("outputs/de_out/Pseudobulk")){dir.create(paste0(dviz_path, "/Pseudobulk"),recursive = T)}
  if (overwrite) {
    write.table(cur_res_tbl,
                paste0("outputs/de_out/Pseudobulk/Dchs_082625_Pseudobulk_", cur_celltype, "_all_genes_", ko, "_", wt, ".txt"),
                sep = '\t',
                quote = FALSE,
                row.names = FALSE)
  }
  
  ## Get only Significant Genes
  
  padj_cutoff <- 0.05
  cur_sig_res <- dplyr::filter(cur_res_tbl, padj < padj_cutoff) %>%
    dplyr::arrange(padj)
  if (overwrite) {
    write.table(cur_sig_res,
                paste0("outputs/de_out/Pseudobulk/Dchs_082625_Pseudobulk_", cur_celltype, "_sig_genes_", ko, "_", wt, ".txt"),
                sep = '\t',
                quote = FALSE,
                row.names = FALSE)
  }
  
  ## Get Scatterplots of Top DE Genes
  
  cur_norm_counts <- counts(cur_dds,
                            normalized = TRUE)
  if(!dir.exists(paste0(dviz_path, "/Scatterplot"))){dir.create(paste0(dviz_path, "/Scatterplot"),recursive = T)}
  if(nrow(cur_sig_res) > 0){
    cur_top_genes <- cur_sig_res %>%
      dplyr::arrange(padj) %>%
      dplyr::pull(gene) %>%
      head(n=20)
    cur_top_norm <- data.frame(cur_norm_counts) %>%
      rownames_to_column(var = "gene") %>%
      dplyr::filter(gene %in% cur_top_genes)
    colnames(cur_top_norm) <- gsub("\\.", "-", colnames(cur_top_norm))
    gathered_top_sig <- cur_top_norm %>%
      gather(colnames(cur_top_norm)[2:length(colnames(cur_top_norm))], key = "samplename", value = "normalized_counts")
    gathered_top_sig <- inner_join(ei[, c("sample", "condition")], gathered_top_sig, by = c("sample" = "samplename"))
    if (scatter ) {
      pdf(paste0("outputs/de_out/viz_de/Scatterplot/PseudoBulk_Scatter_", cur_celltype, "_", ko, "_", wt, ".pdf"))
      print(ggplot(gathered_top_sig) +
              geom_point(aes(x = gene,
                             y = normalized_counts,
                             color = condition),
                         position = position_jitter(w=0.1,h=0)) +
              scale_y_log10() +
              xlab("Genes") +
              ylab("log10 Normalized Counts") +
              ggtitle("Top Significant DE Genes") +
              theme_bw() +
              theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
              theme(plot.title = element_text(hjust = 0.5)))
      dev.off()
    }
    
    ## Get Heatmap of Significant Genes
    
    if(!dir.exists(paste0(dviz_path, "/Heatmap_Sig"))){dir.create(paste0(dviz_path, "/Heatmap_Sig"),recursive = T)}
    cur_sig_norm <- data.frame(cur_norm_counts) %>%
      rownames_to_column(var = "gene") %>%
      dplyr::filter(gene %in% cur_sig_res$gene)
    rownames(cur_sig_norm) <- cur_sig_norm$gene
    colnames(cur_sig_norm) <- gsub("\\.", "-", colnames(cur_sig_norm))
    if (expHeatMap) {
      pdf(paste0("outputs/de_out/viz_de/Heatmap_Sig/PseudoBulk_SigHeatmap_", cur_celltype, "_", ko, "_", wt, ".pdf"))
      print(pheatmap::pheatmap(cur_sig_norm[ , 2:length(colnames(cur_sig_norm))],
                               color = colorRampPalette(c("blue","white", "red"))(100),
                               cluster_rows = F,
                               show_rownames = T,
                               cluster_cols = T,
                               annotation = cur_metadata[, c("condition", "clusterID")],
                               border_color = NA,
                               fontsize = 10,
                               scale = "row",
                               fontsize_row = 10,
                               height = 20))
      dev.off()
    }
    
    if(!dir.exists(paste0(dviz_path, "/Volcano"))){dir.create(paste0(dviz_path, "/Volcano"),recursive = T)}
    cur_res_tbl_thres <- cur_res_tbl %>%
      mutate(threshold = padj < 0.05 & abs(log2FoldChange) >= 0.58)
    if (volcano) {
      EnhancedVolcano(cur_res_tbl_thres,
                      lab = cur_res_tbl_thres$gene,
                      x = "log2FoldChange",
                      y = "padj",
                      title = "Wild-Type vs Knock-In",
                      pCutoff = 0.1,
                      FCcutoff = 0.58,
                      pointSize = 3.0,
                      labSize = 6.0,
                      col=c('grey', 'black', 'blue', 'red3'),
                      colAlpha = 1,
                      legendLabels=c('NotSig','Log2FC','p-val',
                                     'p-val&Log2FC'),
                      legendPosition = 'bottom',
                      legendLabSize = 16,
                      legendIconSize = 5.0,
                      drawConnectors = TRUE,
                      widthConnectors = 0.75) +
        ylim(0,7.5) + xlim(-5,+5)
      ggsave(filename = paste0("outputs/de_out/viz_de/Volcano/PseudoBulk_Volcano_", cur_celltype, "_", ko, "_", wt, ".pdf"), height = 12, width = 12)
    }
  }
}
```

## Running the Expression

### Comparison 1: Wild-type vs. Knock-out 1

```
for(c in 1:length(clusters)){
  PseudobulkAnalysis(c, ko = "KO1", wt = "WT",
                     overwrite = TRUE,
                     PCA = TRUE, 
                     overallHeatMap = TRUE,
                     dispEst = TRUE, 
                     scatter = TRUE,
                     expHeatMap = TRUE, 
                     volcano = TRUE)
}
```

### Comparison 2: Wild-type vs. Knock-out 2

```
for(c in 1:length(clusters)){
  PseudobulkAnalysis(c, ko = "KO2", wt = "WT",
                     overwrite = TRUE,
                     PCA = TRUE, 
                     overallHeatMap = TRUE,
                     dispEst = TRUE, 
                     scatter = TRUE,
                     expHeatMap = TRUE, 
                     volcano = TRUE)
}
```

### Comparison 3: Knock-out 2 vs. Knock-out 1

```
for(c in 1:length(clusters)){
  PseudobulkAnalysis(c, ko = "KO2", wt = "KO1",
                     overwrite = TRUE,
                     PCA = TRUE, 
                     overallHeatMap = TRUE,
                     dispEst = TRUE, 
                     scatter = TRUE,
                     expHeatMap = TRUE, 
                     volcano = TRUE)
}
```

## Heatmap Visualization

```
library(ComplexHeatmap)

## List of genes
new_genes <- c("Ccnt1","Ccnd3", "Ccnjl", "Ccnl2", "Ccnt2", "Ccnh", "Cdc27", 
               "Cdc40", "Cdc73", "Ccnf", "Ccnl1", "Ccny", "Cdca8", "Cdc42", 
               "Cdc14b", "Aurka", "Aurkb")

## Get Cardio Cells Only (Optional)
h5_seurat_class <- subset(h5_seurat_class, manual_celltype %in% c("Cardio", "Cardio_Other"))

## Get Relative Expression
avg_expr <- AverageExpression(
  h5_seurat_class,
  group.by = "condition",
  assays = "RNA",
  slot = "data"
)

expr_mat <- avg_expr$RNA
expr_mat <- expr_mat[new_genes, ]
expr_scaled <- t(scale(t(expr_mat)))

pdf("outputs/de_out/viz_de/Heatmap_RelativeExpression.pdf", width = 6, height = 8)
Heatmap(expr_scaled,
        col=colorRampPalette(c("blue", "white", "red"))(100),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_row_names = TRUE,
        show_column_names = TRUE,
        name = "Relative Expression Heatmap - Cardiomyocytes"
)
dev.off()
```