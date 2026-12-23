packages <- c(
  "Seurat", "slingshot", "tradeSeq", "SingleCellExperiment", "RColorBrewer",
  "scales", "viridis", "UpSetR", "pheatmap", "msigdbr", "fgsea", "knitr",
  "ggplot2", "gridExtra", "pkr", "org.Mm.eg.db", "SparseM", "dplyr", "glue",
  "tidyverse", "rlang", "sctransform", "Matrix", "plotly", "SeuratData",
  "patchwork", "DoubletFinder", "MAST", "DESeq2", "ensembldb", "openxlsx",
  "janitor", "base", "oligo", "affy", "moex10sttranscriptcluster.db", "limma",
  "Biobase", "Biostrings", "devtools", "genefilter", "enrichplot", "ggnewscale",
  "topGO", "geneplotter", "Rgraphviz", "ReactomePA", "multienrichjam",
  "ComplexHeatmap", "edgeR", "gplots", "clusterProfiler", "presto", "CellChat",
  "NMF", "ggalluvial", "psupertime", "BUSpaRse", "stringr",
  "SeuratWrappers", "TSCAN", "scater", "DataScienceR", "xlsx","viridisLite","plotly"
)

lapply(packages, library, character.only = TRUE)

doi <- readRDS("D:/Mouse embryo limb blastema scRNAseq Data 2022/Cut12.5/filtered_feature_bc_matrix/full_dataset_psupertimed.rds")
doi <- ScaleData(doi,features = rownames(doi[["RNA"]]),verbose = FALSE, assay = "RNA")
doi_cut <- subset(doi, subset = group == c("ft","1hpa","3hpa"))
mes <- subset(doi, subset = group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")
DefaultAssay(doi_cut) <- "RNA"
Idents(doi_cut) <- "sample"
DefaultAssay(mes) <- "RNA"
Idents(mes) <- "sample"

#all cells
go_scores <- read.xlsx("D:/Supplementary_figure_genesets_to_score.xlsx",1)
goi <- na.omit(go_scores$Antioxidants)
goi_use <- intersect(goi, rownames(doi_cut))
avg <- AverageExpression(doi_cut, features = goi_use,assays = "RNA",slot = "data",return.seurat = FALSE)$RNA  # matrix: genes x samples
avg_z <- na.omit(t(scale(t(avg))))  # row-wise scaling
pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = F, color = "viridis"(256), scale = "none", border_color = F,
         main = "Anti-oxidant activity", show_rownames = F, name = "z-score")


goi <- na.omit(go_scores$ERK1.2signaling)
goi_use <- intersect(goi, rownames(doi_cut))
avg <- AverageExpression(doi_cut, features = goi_use,assays = "RNA",slot = "data",return.seurat = FALSE)$RNA  # matrix: genes x samples
avg_z <- na.omit(t(scale(t(avg))))  # row-wise scaling
pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = F, color = "viridis"(256), scale = "none", border_color = F,
         main = "ERK1/2 signaling", show_rownames = F, name = "z-score")

goi <- na.omit(go_scores$Pro.inflammatory)
goi_use <- intersect(goi, rownames(doi_cut))
avg <- AverageExpression(doi_cut, features = goi_use,assays = "RNA",slot = "data",return.seurat = FALSE)$RNA  # matrix: genes x samples
avg_z <- na.omit(t(scale(t(avg))))  # row-wise scaling
pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = F, color = "viridis"(256), scale = "none", border_color = F,
         main = "Pro-inflammatory cytokines", show_rownames = T, name = "z-score")

goi <- na.omit(go_scores$Positive.regulation.of.ERK1.2.signaling)
goi_use <- intersect(goi, rownames(doi_cut))
avg <- AverageExpression(doi_cut, features = goi_use,assays = "RNA",slot = "data",return.seurat = FALSE)$RNA  # matrix: genes x samples
avg_z <- na.omit(t(scale(t(avg))))  # row-wise scaling
pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = F, color = "viridis"(256), scale = "none", border_color = F,
         main = "Positive.Regulation of ERK1/2 signaling", show_rownames = F, name = "z-score")


goi <- na.omit(go_scores$Growth.factor.activity)
goi_use <- intersect(goi, rownames(doi_cut))
avg <- AverageExpression(doi_cut, features = goi_use,assays = "RNA",slot = "data",return.seurat = FALSE)$RNA  # matrix: genes x samples
avg_z <- na.omit(t(scale(t(avg))))  # row-wise scaling
pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = F, color = "viridis"(256), scale = "none", border_color = F,
         main = "Growth factor activity", show_rownames = F, name = "z-score")

#only mesenchyme

goi_use <- c("Acta2","Ccn2","Col1a1","Col1a2","Col3a1")
avg <- AverageExpression(mes, features = goi_use,assays = "RNA",slot = "data",return.seurat = FALSE)$RNA  # matrix: genes x samples
avg_z <- na.omit(t(scale(t(avg))))  # row-wise scaling
pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = F, color = "viridis"(256), scale = "row", border_color = T,
         main = "Fibrotic genes", show_rownames = T, name = "z-score")



DoHeatmap(mes,features = goi_use,assay = "RNA",slot = "data") + NoLegend()+scale_fill_viridis_c()

myelo_cut <- subset(doi, subset = group == c("ft","1hpa","3hpa") & cell_type_new == "MYELOID")
DefaultAssay(myelo_cut) <- "RNA"
avg <- AverageExpression(myelo_cut, features = goi_use,assays = "RNA", slot = "scale.data")$RNA# matrix: genes x samples
avg_z <- na.omit(t(scale(t(avg))))  # row-wise scaling
pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = F, color = "viridis"(256), scale = "row", border_color = T,
         main = "Cytokines", show_rownames = T, name = "z-score")

DotPlot(doi, features = c("Il1b","Tnf","Il6"), assay = "RNA", cols = "RdBu",  group.by = "cell_type")

avg <- NULL
expr_df <- AverageExpression(doi_cut, assay ="RNA",slot = "data", features = goi_use, 
                             group.by = "sample")
exprsss <- expr_df[["RNA"]]

scale01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(0, length(x)))          # all equal -> zeros
  (x - rng[1]) / (rng[2] - rng[1])
}


mat_scaled <- t(apply(exprsss, 1, scale01))
colnames(mat_scaled) <- c("uncut","e10.5 3h","e12.5 3h")
pheatmap(mat_scaled,cluster_cols = F,fontsize = 7,color = viridis(n = 256, alpha = 1, begin = 0, end = 1, option = "viridis"),
         name = "z-score", show_colnames = T)







library(Seurat)
library(matrixStats)
library(pheatmap)
library(viridis)

# SETTINGS
obj <- doi_cut
features_use <- goi   # or spon1_network
group_col <- "sample"
assay_use <- "RNA"
slot_use  <- "data"

DefaultAssay(obj) <- assay_use
features_use <- intersect(features_use, rownames(obj[[assay_use]]))

avg_mat <- AverageExpression(
  obj, assays = assay_use, slot = slot_use,
  features = features_use, group.by = group_col,
  return.seurat = FALSE, verbose = FALSE
)[[assay_use]]


# row z-score safely
m <- as.matrix(avg_mat)
sdv <- rowSds(m)
m <- m[is.finite(sdv) & sdv > 0, , drop = FALSE]
mz <- t(scale(t(m)))
mz[!is.finite(mz)] <- 0

pheatmap(
  mz,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  color = viridis(256),
  border_color = NA,
  fontsize = 7,
  name = "z-score"
)

Idents(doi_cut) <- doi_cut$sample
sample_markers <- FindAllMarkers(doi_cut, test.use = "MAST", assay = "RNA", slot = "data")















