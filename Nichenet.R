library(Seurat)
library(viridis)
library(devtools)
library(ggplot2)
library(viridis)
library(SingleCellExperiment)
library(RColorBrewer)
library(scales)
library(scater)
library(rJava)
library(xlsx)
library(pheatmap)
library(DESeq2)
library(MAST)
library(SeuratData)
library(patchwork)
library(DoubletFinder)
library(tidyverse)
library(rlang)
library(glue)
library(dplyr)
library(nichenetr) # Please update to v2.0.6
library(Seurat)
library(SeuratObject)
library(tidyverse)
# install.packages("devtools")
#devtools::install_github("immunogenomics/presto")
library("presto")
# Read Seurat object

get_frequency <- function(x,y,z){freq_table_cc <- prop.table(table(x@meta.data[,y],x@meta.data[,z]), margin = 2)
freq_table_cc  <- as.data.frame(freq_table_cc)
cell_type <- as.character(freq_table_cc$Var1)
group <- as.character(freq_table_cc$Var2)
Frequency <- freq_table_cc$Freq
data <- data.frame(cell_type,group,Frequency)
samples <- levels(x@meta.data[,z])
data$group <- factor(group, samples)
ggplot(data, aes(fill= cell_type, y=Frequency, x= group)) + 
  geom_bar(position="fill", stat="identity", color = "black")+ theme(text = element_text(size = 12))
}

preprocessing <- function (x,y,z){
  x <- RunPCA(x, npcs = 40, verbose = FALSE)
  x <- RunUMAP(x, reduction = "pca", dims = 1:y, n.neighbors = 50, min.dist = 2)
  x <- FindNeighbors(x, reduction = "pca", dims = 1:y,k.param = 7)
  x <- FindClusters(x, resolution = z)}

get_score <- function(x,y){
  x <- AddModuleScore(x, features = list(y), name = paste(deparse(substitute(y))))
}

amputation.combined.renamed <- readRDS("D:/Mouse embryo limb blastema scRNAseq Data 2022/Cut12.5/filtered_feature_bc_matrix/amputation.combined.renamed_integrated_kinetics.rds")
scores <- read.xlsx("D:/R scripts/Scores_gene_sets.xlsx",1)
amputation.combined.renamed$cell_type <- Idents(amputation.combined.renamed)
amputation.combined.renamed$group <- factor(amputation.combined.renamed$group, levels = c("uncut","tf","1hpa","3hpa"))
amputation.combined.renamed$sample <- paste(amputation.combined.renamed$stade,amputation.combined.renamed$group)
amputation.combined.renamed$sample <- factor(amputation.combined.renamed$sample, levels = c("E10.5 uncut","E10.5 tf","E10.5 1hpa","E10.5 3hpa","E12.5 uncut","E12.5 tf","E12.5 1hpa","E12.5 3hpa"))
amputation.combined.renamed$ct_sample <- paste(amputation.combined.renamed$cell_type,amputation.combined.renamed$sample)
amputation.combined.renamed$ct_stade <- paste(amputation.combined.renamed$cell_type,amputation.combined.renamed$stade)
Idents(amputation.combined.renamed) <- amputation.combined.renamed$cell_type
amputation.combined.filtered <- subset(amputation.combined.renamed, idents = c("ERYTHROCYTES"), invert = T)
amputation.combined.renamed <- NULL


Idents(amputation.combined.filtered) <- amputation.combined.filtered$sample
amp_for_blastema <- subset(amputation.combined.filtered, idents = c('E10.5 tf','E10.5 3hpa','E10.5 uncut'))
DimPlot(amp_for_blastema, pt.size = 2)
seuratObj <- amp_for_blastema
seuratObj <- UpdateSeuratObject(seuratObj)
seuratObj <- alias_to_symbol_seurat(seuratObj, "mouse")

# Load in networks
################################
organism <- "mouse"

if(organism == "human"){
  lr_network <- readRDS(url("https://zenodo.org/record/7074291/files/lr_network_human_21122021.rds"))
  ligand_target_matrix <- readRDS(url("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final.rds"))
  weighted_networks <- readRDS(url("https://zenodo.org/record/7074291/files/weighted_networks_nsga2r_final.rds"))
} else if(organism == "mouse"){
  lr_network <- readRDS(url("https://zenodo.org/record/7074291/files/lr_network_mouse_21122021.rds"))
  ligand_target_matrix <- readRDS(url("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final_mouse.rds"))
  weighted_networks <- readRDS(url("https://zenodo.org/record/7074291/files/weighted_networks_nsga2r_final_mouse.rds"))
  
}

lr_network <- lr_network %>% distinct(from, to)


levels(amputation.combined.filtered$cell_type)
# 1. Define set of potential ligands

receiver <- "MESENCHYME_EARLY"
receiver <- "SYMP_NEURONS"
receiver <- "EPITHELIUM"
Idents(seuratObj) <- seuratObj$cell_type
expressed_genes_receiver <- get_expressed_genes(receiver, seuratObj, pct = 0.05)

all_receptors <- unique(lr_network$to)  
expressed_receptors <- intersect(all_receptors, expressed_genes_receiver)
potential_ligands <- lr_network %>% filter(to %in% expressed_receptors) %>% pull(from) %>% unique()



sender_celltypes <- c("FOXD3_SOX10+_NCC")

DefaultAssay(seuratObj) <- "RNA"
# Use lapply to get the expressed genes of every sender cell type separately here
list_expressed_genes_sender <- sender_celltypes %>% unique() %>% lapply(get_expressed_genes, seuratObj, 0.75)
expressed_genes_sender <- list_expressed_genes_sender %>% unlist() %>% unique()
potential_ligands_focused <- intersect(potential_ligands, expressed_genes_sender) 

# Also check 
length(expressed_genes_sender)
## [1] 8492
length(potential_ligands)
## [1] 483
length(potential_ligands_focused)
## [1] 127

condition_oi <-  "E10.5 3hpa"
condition_reference <- "E10.5 tf"

seurat_obj_receiver <- subset(seuratObj, idents = receiver)
DE_table_receiver <-  FindMarkers(object = seurat_obj_receiver,
                                  ident.1 = condition_oi, ident.2 = condition_reference,
                                  group.by = "sample",
                                  min.pct = 0.25) %>% rownames_to_column("gene")

geneset_oi <- DE_table_receiver %>% filter(p_val_adj <= 0.05 & abs(avg_log2FC) >= 0.25) %>% pull(gene)
geneset_oi <- geneset_oi %>% .[. %in% rownames(ligand_target_matrix)]


background_expressed_genes <- expressed_genes_receiver %>% .[. %in% rownames(ligand_target_matrix)]

ligand_activities <- predict_ligand_activities(geneset = geneset_oi,
                                               background_expressed_genes = background_expressed_genes,
                                               ligand_target_matrix = ligand_target_matrix,
                                               potential_ligands = potential_ligands_focused)

ligand_activities <- ligand_activities %>% arrange(-aupr_corrected) %>% dplyr::mutate(rank = rank(dplyr::desc(aupr_corrected)))

p_hist_lig_activity <- ggplot(ligand_activities, aes(x=aupr_corrected)) + 
  geom_histogram(color="black", fill="darkorange")  + 
  geom_vline(aes(xintercept=min(ligand_activities %>% top_n(15, aupr_corrected) %>% pull(aupr_corrected))),
             color="red", linetype="dashed", size=1) + 
  labs(x="ligand activity (PCC)", y = "# ligands") +
  theme_classic()

p_hist_lig_activity

best_upstream_ligands <- ligand_activities %>% top_n(15, aupr_corrected) %>% arrange(-aupr_corrected) %>% pull(test_ligand)
vis_ligand_aupr <- ligand_activities %>% filter(test_ligand %in% best_upstream_ligands) %>%
  column_to_rownames("test_ligand") %>% select(aupr_corrected) %>% arrange(aupr_corrected) %>% as.matrix(ncol = 1)

(make_heatmap_ggplot(vis_ligand_aupr,
                     "Prioritized ligands", "Ligand activity", 
                     legend_title = "AUPR", color = "darkorange") + 
    theme(axis.text.x.top = element_blank()))  


active_ligand_target_links_df <- best_upstream_ligands %>%
  lapply(get_weighted_ligand_target_links,
         geneset = geneset_oi,
         ligand_target_matrix = ligand_target_matrix,
         n = 100) %>%
  bind_rows() %>% drop_na()

active_ligand_target_links <- prepare_ligand_target_visualization(
  ligand_target_df = active_ligand_target_links_df,
  ligand_target_matrix = ligand_target_matrix,
  cutoff = 0.33) 

order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
order_targets <- active_ligand_target_links_df$target %>% unique() %>% intersect(rownames(active_ligand_target_links))

vis_ligand_target <- t(active_ligand_target_links[order_targets,order_ligands])

make_heatmap_ggplot(vis_ligand_target, "Prioritized ligands", "Predicted target genes",
                    color = "purple", legend_title = "Regulatory potential") +scale_fill_gradient2(low = "whitesmoke",  high = "purple")


DotPlot(seuratObj, features = c("Cadm1","Adam10","Adam17"), cols = "RdBu",assay = "RNA")
DotPlot(seuratObj, features = best_upstream_ligands, cols = "RdBu",assay = "RNA")



ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  best_upstream_ligands, expressed_receptors,
  lr_network, weighted_networks$lr_sig) 


vis_ligand_receptor_network <- prepare_ligand_receptor_visualization(
  ligand_receptor_links_df,
  best_upstream_ligands,
  order_hclust = "both") 

(make_heatmap_ggplot(t(vis_ligand_receptor_network), 
                     y_name = "Ligands", x_name = "Receptors",  
                     color = "mediumvioletred", legend_title = "Prior interaction potential"))



##### sender focused approach
ligand_activities_all <- ligand_activities 
best_upstream_ligands_all <- best_upstream_ligands

ligand_activities <- ligand_activities %>% filter(test_ligand %in% potential_ligands_focused)
best_upstream_ligands <- ligand_activities %>% top_n(15, aupr_corrected) %>% arrange(-aupr_corrected) %>%
  pull(test_ligand) %>% unique()
ligand_aupr_matrix <- ligand_activities %>% filter(test_ligand %in% best_upstream_ligands) %>%
  column_to_rownames("test_ligand") %>% select(aupr_corrected) %>% arrange(aupr_corrected)
vis_ligand_aupr <- as.matrix(ligand_aupr_matrix, ncol = 1) 

p_ligand_aupr <- make_heatmap_ggplot(vis_ligand_aupr,
                                     "Prioritized ligands", "Ligand activity", 
                                     legend_title = "AUPR", color = "darkorange") + 
  theme(axis.text.x.top = element_blank())

p_ligand_aupr



# Target gene plot
active_ligand_target_links_df <- best_upstream_ligands %>%
  lapply(get_weighted_ligand_target_links,
         geneset = geneset_oi,
         ligand_target_matrix = ligand_target_matrix,
         n = 100) %>%
  bind_rows() %>% drop_na()

active_ligand_target_links <- prepare_ligand_target_visualization(
  ligand_target_df = active_ligand_target_links_df,
  ligand_target_matrix = ligand_target_matrix,
  cutoff = 0.33) 

order_ligands <- intersect(best_upstream_ligands, colnames(active_ligand_target_links)) %>% rev()
order_targets <- active_ligand_target_links_df$target %>% unique() %>% intersect(rownames(active_ligand_target_links))

vis_ligand_target <- t(active_ligand_target_links[order_targets,order_ligands])

p_ligand_target <- make_heatmap_ggplot(vis_ligand_target, "Prioritized ligands", "Predicted target genes",
                                       color = "purple", legend_title = "Regulatory potential") +
  scale_fill_gradient2(low = "whitesmoke",  high = "purple")

p_ligand_target


# Receptor plot
ligand_receptor_links_df <- get_weighted_ligand_receptor_links(
  best_upstream_ligands, expressed_receptors,
  lr_network, weighted_networks$lr_sig) 

vis_ligand_receptor_network <- prepare_ligand_receptor_visualization(
  ligand_receptor_links_df,
  best_upstream_ligands,
  order_hclust = "both") 

p_ligand_receptor <- make_heatmap_ggplot(t(vis_ligand_receptor_network), 
                                         y_name = "Ligands", x_name = "Receptors",  
                                         color = "mediumvioletred", legend_title = "Prior interaction potential")

p_ligand_receptor


best_upstream_ligands_all %in% rownames(seuratObj) %>% table()

p_dotplot <- DotPlot(subset(seuratObj, cell_type %in% sender_celltypes),
                     features = rev(best_upstream_ligands), cols = "RdYlBu") + 
  coord_flip() +
  scale_y_discrete(position = "right")

p_dotplot

DotPlot(seuratObj, features = rev(best_upstream_ligands), cols = "RdYlBu",assay = "RNA")  +  RotatedAxis()
dev.off()
DotPlot(seuratObj, features = c("C1qa","Megf10"), cols = "RdYlBu",assay = "RNA")  +  RotatedAxis()


celltype_order <- levels(Idents(seuratObj)) 

# Use this if cell type labels are the identities of your Seurat object
# if not: indicate the celltype_col properly
DE_table_top_ligands <- lapply(
  celltype_order[celltype_order %in% sender_celltypes],
  get_lfc_celltype, 
  seurat_obj = seuratObj,
  condition_colname = "sample",
  condition_oi = condition_oi,
  condition_reference = "E10.5 uncut",
  celltype_col = "cell_type",
  min.pct = 0, logfc.threshold = 0,
  features = best_upstream_ligands 
) 

DE_table_top_ligands <- DE_table_top_ligands %>%  reduce(., full_join) %>% 
  column_to_rownames("gene") 

vis_ligand_lfc <- as.matrix(DE_table_top_ligands[rev(best_upstream_ligands), , drop = FALSE])

p_lfc <- make_threecolor_heatmap_ggplot(vis_ligand_lfc,
                                        "Prioritized ligands", "LFC in Sender",
                                        low_color = "midnightblue", mid_color = "white",
                                        mid = median(vis_ligand_lfc), high_color = "red",
                                        legend_title = "LFC")

p_lfc


figures_without_legend <- cowplot::plot_grid(
  p_ligand_aupr + theme(legend.position = "none"),
  p_dotplot + theme(legend.position = "none",
                    axis.ticks = element_blank(),
                    axis.title.y = element_blank(),
                    axis.title.x = element_text(size = 12),
                    axis.text.y = element_text(size = 9),
                    axis.text.x = element_text(size = 9,  angle = 90, hjust = 0)) +
    ylab("Expression in Sender"),
  p_lfc + theme(legend.position = "none",
                axis.title.y = element_blank()),
  p_ligand_target + theme(legend.position = "none",
                          axis.title.y = element_blank()),
  align = "hv",
  nrow = 1,
  rel_widths = c(ncol(vis_ligand_aupr)+6, ncol(vis_ligand_lfc)+7, ncol(vis_ligand_lfc)+8, ncol(vis_ligand_target)))

legends <- cowplot::plot_grid(
  ggpubr::as_ggplot(ggpubr::get_legend(p_ligand_aupr)),
  ggpubr::as_ggplot(ggpubr::get_legend(p_dotplot)),
  ggpubr::as_ggplot(ggpubr::get_legend(p_lfc)),
  ggpubr::as_ggplot(ggpubr::get_legend(p_ligand_target)),
  nrow = 1,
  align = "h", rel_widths = c(1.5, 1, 1, 1))

combined_plot <-  cowplot::plot_grid(figures_without_legend, legends, rel_heights = c(10,5), nrow = 2, align = "hv")
combined_plot
