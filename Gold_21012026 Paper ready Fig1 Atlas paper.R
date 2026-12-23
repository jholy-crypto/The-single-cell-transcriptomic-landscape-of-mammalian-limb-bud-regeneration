#####################################
#import packages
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
  "NMF", "ggalluvial", "psupertime", "BUSpaRse", "tidymodels",
  "SeuratWrappers", "TSCAN", "scater", "DataScienceR", "xlsx","viridisLite","plotly"
)

lapply(packages, library, character.only = TRUE)
###########################################################
#define functions

plot_umap3d_feature <- function(
  seu,
  feature_gene,
  reduction = "umap3d",
  n_colors = 256,
  point_size = 1,
  opacity = 0.9,
  camera = list(
    eye = list(x = -2.42, y = -0.8, z = 0.789),
    center = list(x = 0, y = 0, z = 0),
    up = list(x = 0, y = 0, z = 1)
  ),
  drop_alpha = TRUE,
  order_points = TRUE
) {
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


get_frequency <- function(x, y, z) {
  # Drop unused levels up front
  ct  <- droplevels(x@meta.data[, y, drop = TRUE])
  grp <- droplevels(x@meta.data[, z, drop = TRUE])
  
  # Build frequency table
  freq_table_cc <- prop.table(table(ct, grp), margin = 2)
  df <- as.data.frame(freq_table_cc)
  names(df) <- c("cell_type", "group", "Frequency")
  
  # Remove zero-frequency rows (belt-and-suspenders)
  df <- subset(df, Frequency > 0)
  
  # Ensure factors only include present levels (controls legend)
  df$cell_type <- droplevels(factor(df$cell_type))
  df$group     <- droplevels(factor(df$group))
  
  ggplot(df, aes(fill = cell_type, y = Frequency, x = group)) +
    geom_bar(position = "fill", stat = "identity", color = "black") +
    theme(text = element_text(size = 12))
}

#####################################
#### import datasets
amputation.combined.filtered <- readRDS("D:/Mouse embryo limb blastema scRNAseq Data 2022/Cut12.5/filtered_feature_bc_matrix/amputation.combined.renamed_integrated_kinetics_final.rds")
scores <- read.xlsx("D:/R scripts/Scores_gene_sets.xlsx",1)
##############################################################################
#Fig1B
amputation.combined.filtered <- RunUMAP(amputation.combined.filtered,dims = 1:20,n.components = 3L)
plot.data <- FetchData(object = amputation.combined.filtered, vars = c("UMAP_1", "UMAP_2", "UMAP_3", "cell_type"))
plot.data$label <- paste(rownames(plot.data))
plot_ly(data = plot.data, x = ~UMAP_1, y = ~UMAP_2, z = ~UMAP_3, color = ~cell_type, colors = hue_pal()(11),
        type = "scatter3d", mode = "markers",marker = list(size = 1, width=2),text=~label,hoverinfo="text") 

#Fig1C
Idents(amputation.combined.filtered) <- amputation.combined.filtered$group
levels(amputation.combined.filtered)
i <- subset(amputation.combined.filtered, idents = c("uncut"))
Idents(i) <- i$cell_type
all_markers <- FindAllMarkers(i,only.pos = TRUE, test.use = "MAST",assay ="RNA")

all_markers %>% 
  group_by(cluster)%>% 
  dplyr::filter(avg_log2FC > 1)%>% 
  slice_head(n =3)%>%
  ungroup() -> top3

DotPlot(i, features = top3$gene) + RotatedAxis() +scale_color_viridis(discrete = F, option = "D")

p <- DotPlot(i,features = top3$gene,assay = "RNA", scale = TRUE) + RotatedAxis() +scale_color_viridis(discrete = F, option = "D")
p$data$avg.exp.scaled <- scales::rescale(p$data$avg.exp.scaled, to = c(0, 1), na.rm = TRUE)
pal <- rev(colorRampPalette(brewer.pal(11, "RdBu"))(256))
keep <- pal[round(0.10*length(pal)) : round(0.90*length(pal))]
p + labs(
  color = "Scaled expression",
  size  = "% expressed"
)

#Fig1D
amputation.combined.filtered <- RunUMAP(amputation.combined.filtered,dims = 1:20,n.components = 3L,reduction.name = "umap3d",reduction.key  = "UMAP3D_")


plot_umap3d_feature(amputation.combined.filtered, "Prrx1")$plot
plot_umap3d_feature(amputation.combined.filtered, "Krt5")$plot
plot_umap3d_feature(amputation.combined.filtered, "Apoe")$plot
plot_umap3d_feature(amputation.combined.filtered, "Sox10")$plot
plot_umap3d_feature(amputation.combined.filtered, "Elavl3")$plot
plot_umap3d_feature(amputation.combined.filtered, "Pax6")$plot
plot_umap3d_feature(amputation.combined.filtered, "Cdh5")$plot
plot_umap3d_feature(amputation.combined.filtered, "Met")$plot
plot_umap3d_feature(amputation.combined.filtered, "Myog")$plot
plot_umap3d_feature(amputation.combined.filtered, "Ednrb")$plot
plot_umap3d_feature(amputation.combined.filtered, "Foxd3")$plot


###################################################################
#Fig1E and Fig1F

Idents(amputation.combined.filtered) <- amputation.combined.filtered$stade
e10.5 <- subset(amputation.combined.filtered, idents = "E10.5")
e12.5 <- subset(amputation.combined.filtered, idents = "E12.5")
#Fig1E 
get_frequency(e10.5, "cell_type", "sample") +
  scale_fill_manual(values = hue_pal()(11), drop = TRUE)+ RotatedAxis()
#Fig1F
get_frequency(e12.5, "cell_type", "sample") +
  scale_fill_manual(values = hue_pal()(11), drop = TRUE)+ RotatedAxis()
