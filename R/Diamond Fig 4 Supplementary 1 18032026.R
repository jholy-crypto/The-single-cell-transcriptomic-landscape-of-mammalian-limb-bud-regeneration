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


DimPlot(doi)

################################################

### dotplot for spondin network
top_ligands <- c("Spon1","Gpc3","Mif","Timp3","Igf2","Mdk","Nid1",
                 "Postn","Serpine2","Ptn","Igfbp4","Mmp14","Calr","Hsp90b1",
                 "Vcan","Lgals1","Psap") 


spon1_network <- c("Lrp8","Aplp1","App","Apbb1",
                   "Vldlr","Dab1","Solr1","Aplp2","B3glct","Rspo1") #high confidence

goi_use = spon1_network
#all_cells
i = subset(doi, subset = sample == "E10.5 3hpa")
DefaultAssay(i) <- "RNA"
p <- DotPlot(i,features = top_ligands,assay = "RNA", group.by = "cell_type",scale = TRUE) + RotatedAxis()+scale_color_viridis(discrete = F, option = "D")
p$data$avg.exp.scaled <- scales::rescale(p$data$avg.exp.scaled, to = c(0, 1), na.rm = TRUE)
p$data$avg.exp.scaled <- scales::rescale(p$data$avg.exp.scaled, to = c(0, 1), na.rm = TRUE)
pal <- rev(colorRampPalette(brewer.pal(11, "RdBu"))(256))
keep <- pal[round(0.10*length(pal)) : round(0.90*length(pal))]
p + labs(color = "Scaled expression",size  = "% expressed")

VlnPlot(data, group.by = "cell_type_new", features = "App",pt.size = 0)

i = subset(doi, subset = sample == c("E10.5 uncut","E10.5 3hpa")&cell_type == c("FOXD3+SOX10+_NC/NCdC"))
DefaultAssay(i) <- "RNA"
p <- DotPlot(i,features = top_ligands,assay = "RNA", scale = TRUE,group.by = "sample", cluster.idents = T) + RotatedAxis()+scale_color_viridis(discrete = F, option = "D")
p$data$avg.exp.scaled <- scales::rescale(p$data$avg.exp.scaled, to = c(0, 1), na.rm = TRUE)
p$data$avg.exp.scaled <- scales::rescale(p$data$avg.exp.scaled, to = c(0, 1), na.rm = TRUE)
pal <- rev(colorRampPalette(brewer.pal(11, "RdBu"))(256))
keep <- pal[round(0.10*length(pal)) : round(0.90*length(pal))]
p + labs(color = "Scaled expression",size  = "% expressed")

i = subset(doi, subset = sample == c("E10.5 3hpa","E12.5 3hpa")&cell_type == c("FOXD3+SOX10+_NC/NCdC"))
DefaultAssay(i) <- "RNA"
p <- DotPlot(i,features = top_ligands,assay = "RNA", scale = T,group.by = "sample", cluster.idents = T) + RotatedAxis()+scale_color_viridis(discrete = F, option = "D")
p$data$avg.exp.scaled <- scales::rescale(p$data$avg.exp.scaled, to = c(0, 1), na.rm = TRUE)
p$data$avg.exp.scaled <- scales::rescale(p$data$avg.exp.scaled, to = c(0, 1), na.rm = TRUE)
pal <- rev(colorRampPalette(brewer.pal(11, "RdBu"))(256))
keep <- pal[round(0.10*length(pal)) : round(0.90*length(pal))]
p + labs(color = "Scaled expression",size  = "% expressed")




i <- subset(doi, subset = sample == "E10.5 3hpa")
avg <- AverageExpression(i, features = spon1_network,assays = "RNA",slot = "data",return.seurat = FALSE, group.by = "cell_type")$RNA  # matrix: genes x samples
avg_z <- t(na.omit(t(scale(t(avg)))))
pheatmap(avg_z, cluster_rows = TRUE, cluster_cols = T, 
         scale = "Column", border_color = T,main = "ligands", show_rownames = T, 
         name = "z-score", fontsize = 15, color = viridis(256))













