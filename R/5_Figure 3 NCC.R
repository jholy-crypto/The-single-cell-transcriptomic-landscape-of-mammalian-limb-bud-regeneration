


#import  libraries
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

#import data
doi <- readRDS("D:/Mouse embryo limb blastema scRNAseq Data 2022/Cut12.5/filtered_feature_bc_matrix/full_dataset_psupertimed.rds")
doi <- ScaleData(doi,features = rownames(doi[["RNA"]]),verbose = FALSE, assay = "RNA")
doi_cut <- subset(doi, subset = group == c("ft","1hpa","3hpa"))
go_scores <- read.xlsx("D:/Supplementary_figure_genesets_to_score.xlsx",1)


#Fig3A
DimPlot(doi)
DefaultAssay(doi) <- "RNA"
FeaturePlot(doi, features = "Foxd3", slot = "data", order = T) + scale_color_viridis_c()
FeaturePlot(doi, features = "Ednrb", slot = "data", order = T) + scale_color_viridis_c()
FeaturePlot(doi, features = "Sox10", slot = "data", order = T) + scale_color_viridis_c()

p <- DotPlot(doi,features = c("Foxd3","Sox10","Plp1","Cdh19"),assay = "RNA",group.by = "cell_type",scale = TRUE,dot.scale = 3) 
p$data$avg.exp.scaled <- scales::rescale(p$data$avg.exp.scaled, to = c(0, 1), na.rm = TRUE)
p + scale_color_viridis_c(option = "D") +scale_size_continuous(limits = c(0, 100),breaks = c(0, 25, 50, 75, 100),range  = c(0.5, 6)) +
    guides(size = guide_legend(override.aes = list(alpha = 1))) +
    theme(legend.key.height = grid::unit(0.5, "cm"),legend.key.width  = grid::unit(0.5, "cm")) +
    labs(color = "Scaled expression", size = "Percent expressed")


#Fig3B

doi <- RunUMAP(doi,dims = 1:20,n.components = 3L)
plot.data <- FetchData(object = doi, vars = c("UMAP_1", "UMAP_2", "UMAP_3", "cell_type"))
plot.data$label <- paste(rownames(plot.data))
plot_ly(data = plot.data, x = ~UMAP_1, y = ~UMAP_2, z = ~UMAP_3, color = ~cell_type, colors = hue_pal()(11),
        type = "scatter3d", mode = "markers",marker = list(size = 1, width=2),text=~label,hoverinfo="text") 



plot_umap3d_feature <- function(seu,feature_gene,reduction = "umap3d",n_colors = 256,point_size = 1,opacity = 0.9,camera = list(eye = list(x = -2.42, y = -0.8, z = 0.789),center = list(x = 0, y = 0, z = 0),up = list(x = 0, y = 0, z = 1)),drop_alpha = TRUE,order_points = TRUE) {
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Install Seurat")
  if (!requireNamespace("plotly", quietly = TRUE)) stop("Install plotly")
  if (!requireNamespace("viridisLite", quietly = TRUE)) stop("Install viridisLite")
  
  if (!reduction %in% names(seu@reductions)) {
    stop(sprintf("Reduction '%s' not found in seu@reductions.", reduction))
  }
  
  emb <- Seurat::Embeddings(seu, reduction)
  if (ncol(emb) < 3) stop(sprintf("Reduction '%s' has < 3 dimensions.", reduction))
  
  df <- as.data.frame(emb[, 1:3, drop = FALSE])
  colnames(df) <- c("UMAP1", "UMAP2", "UMAP3")
  df$expr <- Seurat::FetchData(seu, vars = feature_gene)[, 1]
  order_points <- TRUE
  if (order_points) {
    df <- df[order(df$expr), ]   # low ??? high (high drawn last)
  }
  # ---- map expression -> hex colors (no colorscale object => no colorbar possible)
  pal <- viridisLite::viridis(n_colors)
  if (drop_alpha) pal <- substr(pal, 1, 7)
  
  rng <- range(df$expr, na.rm = TRUE)
  if (is.finite(rng[1]) && is.finite(rng[2]) && rng[2] > rng[1]) {
    t <- (df$expr - rng[1]) / (rng[2] - rng[1])              # 0..1
    idx <- pmax(1, pmin(n_colors, floor(t * (n_colors - 1)) + 1))
  } else {
    idx <- rep(ceiling(n_colors / 2), nrow(df))
  }
  df$col <- pal[idx]
  
  p <- plotly::plot_ly(
    data = df,
    x = ~UMAP1, y = ~UMAP2, z = ~UMAP3,
    type = "scatter3d", mode = "markers",
    marker = list(
      size = point_size,
      opacity = opacity,
      color = ~col   # <-- precomputed colors (no scale bar)
    ),
    hoverinfo = "text",
    text = ~paste0(
      feature_gene, ": ", round(expr, 2), "<br>",
      "UMAP1: ", round(UMAP1, 2), "<br>",
      "UMAP2: ", round(UMAP2, 2), "<br>",
      "UMAP3: ", round(UMAP3, 2)
    )
  ) %>%
    plotly::layout(
      scene = list(
        camera = camera,
        xaxis = list(visible = FALSE),
        yaxis = list(visible = FALSE),
        zaxis = list(visible = FALSE),
        bgcolor = "white"
      ),
      paper_bgcolor = "white",
      plot_bgcolor  = "white",
      showlegend = FALSE,
      margin = list(l = 0, r = 0, b = 0, t = 0)
    ) %>%
    plotly::config(displayModeBar = FALSE, displaylogo = FALSE)
  
  return(list(plot = p, data = df))
}

doi <- RunUMAP(doi,dims = 1:20,n.components = 3L,reduction.name = "umap3d",reduction.key  = "UMAP3D_")
plot_umap3d_feature(doi, "Sox10")$plot
plot_umap3d_feature(doi, "Ednrb")$plot
plot_umap3d_feature(doi, "Foxd3")$plot

#3D NCC

ncc <- subset(doi, idents = c("FOXD3+SOX10+_NC/NCdC"))
ncc <- subset(ncc, Sox10 > 0.5)
DimPlot(ncc)
ncc <- ScaleData(ncc,features = rownames(doi[["RNA"]]),verbose = FALSE, assay = "RNA")

Idents(ncc) <- ncc$stade
DimPlot(ncc, cols = c("gold","red"))

preprocessing <- function (x,y,z){
  x <- FindVariableFeatures(x)
  x <- RunPCA(x, npcs = 40, verbose = FALSE)
  x <- RunUMAP(x, reduction = "pca", dims = 1:y)
  x <- FindNeighbors(x, reduction = "pca", dims = 1:y,k.param = 7)
  x <- FindClusters(x, resolution = z)}
ncc <- preprocessing(ncc, 15 , 0.5)
Idents(ncc) <- ncc$stade
DimPlot(ncc, cols = c("red","gold"))
ElbowPlot(ncc,ndims = 30)

DimPlot(ncc, group.by = "seurat_clusters")
Idents(ncc) <- "seurat_clusters"
ncc_markers <- FindAllMarkers(ncc)

ncc$seurat_clusters
library(plotly)

yourseuratobject <- ncc
yourseuratobject <- RunUMAP(yourseuratobject,dims = 1:20,n.components = 3L)
Embeddings(object = yourseuratobject, reduction = "umap")
plot.data <- FetchData(object = yourseuratobject, vars = c("UMAP_1", "UMAP_2", "UMAP_3", "stade"))
plot.data$label <- paste(rownames(plot.data))
plot_ly(data = plot.data, x = ~UMAP_1, y = ~UMAP_2, z = ~UMAP_3, color = ~stade, colors = c("gold","red"),
        type = "scatter3d", mode = "markers",marker = list(size = 2, width=2),text=~label,hoverinfo="text") 



#Fig3C/3D

VlnPlot(ncc, features = "Sox10", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")
VlnPlot(ncc, features = "Foxd3", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")
VlnPlot(ncc, features = "Tfap2a", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")
VlnPlot(ncc, features = "Serpine2", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")
VlnPlot(ncc, features = "Gap43", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")
VlnPlot(ncc, features = "Prrx1", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")
VlnPlot(ncc, features = "Mitf", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")
VlnPlot(ncc, features = "Neurod4", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")
VlnPlot(ncc, features = "Phox2b", pt.size = 0, cols = c("gold","red"), group.by = "stade", assay = "RNA", slot = "data")

#Fig3E
#Fig3F
#Fig3J
#Figure 3K









mes <- subset(doi, subset = group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")
myelo <- subset(doi, subset = group == c("ft","1hpa","3hpa") & cell_type_new == "MYELOID")


