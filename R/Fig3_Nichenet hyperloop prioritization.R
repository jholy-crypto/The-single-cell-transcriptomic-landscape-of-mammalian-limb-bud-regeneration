######################################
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
library("presto")
library(biomaRt)
# Read Seurat object
########################################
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

#################################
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

Idents(amputation.combined.filtered) <- amputation.combined.filtered$sample
amp_for_blastema <- subset(amputation.combined.filtered, idents = c('E10.5 tf','E10.5 3hpa'))
DimPlot(amp_for_blastema, pt.size = 2)
####################################
#seuratObj <- amp_for_blastema
#seuratObj <- UpdateSeuratObject(seuratObj)
#seuratObj <- alias_to_symbol_seurat(seuratObj, "mouse")

seuratObj <- amputation.combined.filtered
seuratObj <- UpdateSeuratObject(seuratObj)
seuratObj <- alias_to_symbol_seurat(seuratObj, "mouse")

#########################################
# Load in networks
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

DefaultAssay(seuratObj) <- "RNA"
Idents(seuratObj) <- seuratObj$cell_type

###########################################
blastemal_cells <- levels(seuratObj$cell_type)
# Define receiver cell types to iterate through
receiver_list <- blastemal_cells  # replace with your real targets
condition_oi <- "E10.5 3hpa"
primary_reference <- "E10.5 tf"
fallback_reference <- "E10.5 uncut"
sender_celltypes <- c("FOXD3_SOX10+_NCC")

prior_table_list <- list()
skipped_receivers <- c()
ligand_activity_list <- list()

# -- Reference condition selector --
get_reference_condition <- function(seurat_object, receiver, primary, fallback, condition_colname = "sample", min_cells = 3) {
  Idents(seurat_object) <- seurat_object$cell_type
  
  # 1. Check if receiver exists in object
  if (!(receiver %in% unique(seurat_object$cell_type))) return(NULL)
  
  # 2. Subset receiver cells
  receiver_cells <- subset(seurat_object, subset = cell_type == receiver)
  if (ncol(receiver_cells) == 0) return(NULL)
  
  # 3. Count cells per condition
  cell_counts <- table(receiver_cells[[condition_colname]])
  
  # 4. Apply thresholded logic
  if (primary %in% names(cell_counts) && cell_counts[primary] >= min_cells) {
    return(primary)
  } else if (fallback %in% names(cell_counts) && cell_counts[fallback] >= min_cells) {
    return(fallback)
  } else {
    return(NULL)  # Neither has enough cells
  }
}
# -- Start receiver loop --
for (receiver in receiver_list) {
  message(glue("???? Running NicheNet for receiver: {receiver}"))
  
  # Check receiver exists in object
  if (!(receiver %in% unique(seuratObj$cell_type))) {
    message(glue("??? Receiver '{receiver}' not found in object. Skipping.\n"))
    skipped_receivers <- c(skipped_receivers, receiver)
    next
  }
  
  condition_reference <- get_reference_condition(
    seurat_object = seuratObj,
    receiver = receiver,
    primary = primary_reference,
    fallback = fallback_reference,
    condition_colname = "sample",
    min_cells = 3
  )
  
  if (is.null(condition_reference)) {
    message(glue("??? Skipping {receiver}: No valid reference condition with ??? 3 cells"))
    skipped_receivers <- c(skipped_receivers, receiver)
    next
  }
  
  # Step 1: Expression
  expressed_genes_receiver <- tryCatch({
    get_expressed_genes(receiver, seuratObj, pct = 0.25)
  }, error = function(e) {
    message(glue("??? Failed to get expressed genes for {receiver}. Skipping.\n"))
    skipped_receivers <- c(skipped_receivers, receiver)
    return(NULL)
  })
  if (is.null(expressed_genes_receiver)) next
  
  list_expressed_genes_sender <- sender_celltypes %>%
    lapply(get_expressed_genes, seuratObj, 0.5)
  expressed_genes_sender <- list_expressed_genes_sender %>% unlist() %>% unique()
  
  expressed_ligands <- intersect(unique(lr_network$from), expressed_genes_sender)
  expressed_receptors <- intersect(unique(lr_network$to), expressed_genes_receiver)
  
  potential_ligands <- lr_network %>%
    filter(from %in% expressed_ligands & to %in% expressed_receptors) %>%
    pull(from) %>% unique()
  
  # Step 2: DE for geneset of interest
  seurat_obj_receiver <- tryCatch({
    subset(seuratObj, subset = cell_type == receiver)
  }, error = function(e) {
    message(glue("??? Could not subset {receiver}. Skipping."))
    skipped_receivers <- c(skipped_receivers, receiver)
    return(NULL)
  })
  if (is.null(seurat_obj_receiver) || ncol(seurat_obj_receiver) == 0) {
    message(glue("?????? No cells for receiver {receiver}, skipping"))
    skipped_receivers <- c(skipped_receivers, receiver)
    next
  }
  
  DE_table_receiver <- tryCatch({
    FindMarkers(
      object = seurat_obj_receiver,
      ident.1 = condition_oi,
      ident.2 = condition_reference,
      group.by = "sample",
      min.pct = 0.05, 
      
    ) %>% rownames_to_column("gene")
  }, error = function(e) {
    message(glue("??? DE failed for {receiver}. Skipping.\n"))
    skipped_receivers <- c(skipped_receivers, receiver)
    return(NULL)
  })
  if (is.null(DE_table_receiver)) next
  
  geneset_oi <- DE_table_receiver %>%
    filter(p_val_adj <= 0.1 & abs(avg_log2FC) >= 0.1) %>%
    pull(gene) %>%
    intersect(rownames(ligand_target_matrix))
  
  if (length(geneset_oi) < 2) {
    message(glue("?????? Too few DEGs for {receiver}, skipping.\n"))
    skipped_receivers <- c(skipped_receivers, receiver)
    next
  }
  
  background_expressed_genes <- expressed_genes_receiver %>%
    intersect(rownames(ligand_target_matrix))
  
  # Step 3: Ligand activity
  ligand_activities <- predict_ligand_activities(
    geneset = geneset_oi,
    background_expressed_genes = background_expressed_genes,
    ligand_target_matrix = ligand_target_matrix,
    potential_ligands = potential_ligands
  ) %>%
    arrange(-aupr_corrected) %>%
    mutate(rank = rank(desc(aupr_corrected)))
  ligand_activity_list[[receiver]] <- ligand_activities
  # Step 4: Info + Prioritization
  lr_network_filtered <- lr_network %>%
    filter(from %in% expressed_ligands & to %in% expressed_receptors)

  info_tables <- generate_info_tables(
    seuratObj,
    celltype_colname = "cell_type",
    senders_oi = sender_celltypes,
    receivers_oi = receiver,
    lr_network = lr_network_filtered,
    condition_colname = "sample",
    condition_oi = condition_oi,
    condition_reference = condition_reference,
    scenario = "one_condition"
  )
  
  prior_table <- generate_prioritization_tables(
    info_tables$sender_receiver_info,
    info_tables$sender_receiver_de,
    ligand_activities,
    info_tables$lr_condition_de,
    prioritizing_weights = c(
      "de_ligand" = 10,
      "de_receptor" = 0,
      "activity_scaled" = 2,
      "exprs_ligand" = 2,
      "exprs_receptor" = 1,
      "ligand_condition_specificity" = 2,
      "receptor_condition_specificity" = 0
    )
  )
  
  # Step 5: Filter for secreted
  ensembl <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
  genes <- prior_table$ligand
  
  go_data <- getBM(
    attributes = c("external_gene_name", "go_id", "name_1006", "namespace_1003"),
    filters = "external_gene_name",
    values = genes,
    mart = ensembl
  )
  secreted_go <- subset(go_data, namespace_1003 == "cellular_component" &
                          grepl("secreted|extracellular", name_1006, ignore.case = TRUE))
  secreted <- unique(secreted_go$external_gene_name)
  prior_table_filtered <- prior_table%>%
    filter(ligand %in% secreted) %>%
    filter(!grepl("Col|Lam|Itg|Krt|Eln", ligand, ignore.case = TRUE))
  
  # Save results
  prior_table_list[[receiver]] <- prior_table_filtered
  message(glue("??? Finished {receiver}: {nrow(prior_table_filtered)} interactions retained.\n"))
}

# Show skipped receivers
if (length(skipped_receivers) > 0) {
  message("?????? Skipped receivers due to errors or missing data:")
  print(skipped_receivers)
} else {
  message("??? All receivers processed successfully.")
}



library(dplyr)
library(purrr)

# Assuming you have a list of prior tables, e.g.:
# prior_table_list <- list(prior_table_CD8, prior_table_CD4, prior_table_Treg, ...)

# Step 1: Combine all tables into one
prior_all <- bind_rows(prior_table_list)

loi <- list("MESENCHYME_EARLY" = prior_table_list[["MESENCHYME_EARLY"]],"SYMP_NEURONS" = prior_table_list[["SYMP_NEURONS"]], "EPITHELIUM" = prior_table_list[["EPITHELIUM"]])
prior_all <- bind_rows(loi)


# Step 2: Aggregate to ligand level
ligand_summary <- prior_all %>%
  group_by(ligand) %>%
  summarise(
    cumulative_score = sum(prioritization_score, na.rm = TRUE),
    mean_score = mean(prioritization_score, na.rm = TRUE),
    max_score = max(prioritization_score, na.rm = TRUE),
    num_LR_pairs = n(),  # number of ligand-receptor-sender-receiver rows
    num_receivers = n_distinct(receiver)
  ) %>%
  arrange(desc(cumulative_score))

prior_table <- prior_table %>%
  filter(ligand %in% secreted) %>%
  filter(!grepl("Col|Lam|Itg|Krt|Eln", ligand, ignore.case = TRUE))

DotPlot(amp_for_blastema, group.by = "cell_type", feature = c("Nid1","Timp3","Spon1","Mdk","Postn"), assay = "RNA",cols = "RdBu", split.by = "group" )

VlnPlot(amp_for_blastema, group.by = "cell_type", feature = c("App"), assay = "RNA", split.by = "group") + RotatedAxis()


####################################


ensembl <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
genes <- la$test_ligand

go_data <- getBM(
  attributes = c("external_gene_name", "go_id", "name_1006", "namespace_1003"),
  filters = "external_gene_name",
  values = genes,
  mart = ensembl
)
secreted_go <- subset(go_data, namespace_1003 == "cellular_component" &
                        grepl("secreted|extracellular", name_1006, ignore.case = TRUE))
secreted <- unique(secreted_go$external_gene_name)
la_filtered <- la%>%
  filter(test_ligand %in% secreted) %>%
  filter(!grepl("Col|Lam|Itg|Krt|Eln", test_ligand, ignore.case = TRUE))














