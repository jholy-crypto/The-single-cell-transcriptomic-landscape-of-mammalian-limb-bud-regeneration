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
doi <- readRDS("D:/all before 19112026/Mouse embryo limb blastema scRNAseq Data 2022/Cut12.5/filtered_feature_bc_matrix/full_dataset_psupertimed.rds")
doi <- ScaleData(doi,features = rownames(doi[["RNA"]]),verbose = FALSE, assay = "RNA")
doi_cut <- subset(doi, subset = group == c("ft","1hpa","3hpa"))
mes <- subset(doi, subset = group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")
myelo <- subset(doi, subset = group == c("ft","1hpa","3hpa") & cell_type_new == "MYELOID")

go_scores <- read.xlsx("D:/all before 19112026/Supplementary_figure_genesets_to_score.xlsx",1)

#import functions
my_heatmap <- function(x, y, z){
  # extract matrix
  avg <- Seurat::AverageExpression(
    object = x,
    assays = "RNA",
    slot = "data",
    features = y,
    group.by = "sample",
    return.seurat = FALSE,
    verbose = FALSE
  )[["RNA"]]
  
  # safe row-wise zscore (won't crash on sd=0)
  m0 <- as.matrix(avg)
  mu <- rowMeans(m0, na.rm = TRUE)
  sdv <- apply(m0, 1, stats::sd, na.rm = TRUE)
  sdv_safe <- ifelse(is.finite(sdv) & sdv > 0, sdv, 1)
  m <- sweep(m0, 1, mu, "-")
  m <- sweep(m, 1, sdv_safe, "/")
  m[!is.finite(m)] <- 0
  
  # color scale
  lim <- as.numeric(stats::quantile(abs(m), 0.98, na.rm = TRUE))
  if (!is.finite(lim) || lim == 0) lim <- 1
  breaks <- seq(-lim, lim, length.out = 256)
  col_fun <- circlize::colorRamp2(breaks, viridisLite::viridis(256))
  
  # annotation
  right_anno <- NULL
  if (!is.null(z) && length(z) > 0) {
    z_use <- intersect(z, rownames(m))
    at <- match(z_use, rownames(m))
    at <- at[!is.na(at)]
    
    right_anno <- ComplexHeatmap::rowAnnotation(
      mark = ComplexHeatmap::anno_mark(
        at = at,
        labels = rownames(m)[at],
        labels_gp = grid::gpar(fontsize = 10),
        padding = 0.1,                     # <-- reduces vertical overflow
        link_gp = grid::gpar(lwd = 1),
        extend = grid::unit(0, "mm")       # <-- don't extend past heatmap height
      ),
      width = grid::unit(2, "cm")
    )
  }
  
  ht <- ComplexHeatmap::Heatmap(
    m,
    name = "z-score",
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    right_annotation = right_anno,
    show_row_names = FALSE,
    col = col_fun
  )
  
  ComplexHeatmap::draw(ht, merge_legends = TRUE)
}

avg_expression_over_time <- function(seu,gene,assay = NULL,slot = "data",sample_col = "sample",time_col = "timepoint",
                                     stage_col = "stage",time_order = NULL,stage_order = NULL,show_points = TRUE,ci = TRUE,stage_colors = NULL,y_limits = NULL,
                                     y_auto = TRUE,y_margin = 0.05,normalize_by_baseline = FALSE,baseline_time = NULL,ratio = FALSE,return_data = TRUE
){
  if (is.null(assay)) assay <- DefaultAssay(seu)
  if (!gene %in% rownames(seu[[assay]])) {
    stop(sprintf("Gene '%s' not found in assay '%s'.", gene, assay))
  }
  need_meta <- c(sample_col, time_col, stage_col)
  if (!all(need_meta %in% colnames(seu[[]]))) {
    stop("Missing metadata columns: ", paste(setdiff(need_meta, colnames(seu[[]])), collapse = ", "))
  }
  if (!slot %in% c("data","counts","scale.data")) {
    stop("slot must be one of 'data','counts','scale.data'")
  }
  
  # pull per-cell expression + metadata
  df <- FetchData(
    seu, vars = c(gene, sample_col, time_col, stage_col),
    assay = assay, slot = slot
  ) %>%
    tibble::as_tibble() %>%
    dplyr::rename(
      expr  = !!gene,
      sample = !!sample_col,
      time   = !!time_col,
      stage  = !!stage_col
    )
  
  # factor ordering
  if (is.null(time_order)) {
    suppressWarnings(num_time <- as.numeric(as.character(df$time)))
    if (all(!is.na(num_time))) {
      time_order <- sort(unique(num_time))
      df$time <- factor(num_time, levels = time_order)
    } else {
      time_order <- sort(unique(as.character(df$time)))
      df$time <- factor(df$time, levels = time_order)
    }
  } else {
    df$time <- factor(df$time, levels = time_order)
  }
  if (is.null(stage_order)) stage_order <- sort(unique(as.character(df$stage)))
  df$stage  <- factor(df$stage, levels = stage_order)
  df$sample <- factor(df$sample)
  
  # per-sample mean expression at each time ? stage
  per_sample_summary <- df %>%
    group_by(stage, time, sample) %>%
    summarise(
      n_cells   = n(),
      mean_expr = mean(expr, na.rm = TRUE),
      sd_expr   = sd(expr, na.rm = TRUE),
      .groups   = "drop"
    )
  
  # optional normalization by each sample's baseline time
  if (normalize_by_baseline) {
    if (is.null(baseline_time)) stop("Set baseline_time when normalize_by_baseline=TRUE.")
    if (!baseline_time %in% levels(per_sample_summary$time)) {
      stop("baseline_time not found among time levels.")
    }
    base_vals <- per_sample_summary %>%
      filter(time == baseline_time) %>%
      select(stage, sample, base = mean_expr)
    
    per_sample_summary <- per_sample_summary %>%
      left_join(base_vals, by = c("stage","sample")) %>%
      mutate(
        mean_expr = if (ratio) mean_expr / base else mean_expr - base
      ) %>%
      select(-base)
  }
  
  # stage-level mean (across samples) with CI
  per_stage_summary <- per_sample_summary %>%
    group_by(stage, time) %>%
    summarise(
      mean_of_means = mean(mean_expr, na.rm = TRUE),
      sd_of_means   = sd(mean_expr, na.rm = TRUE),
      n_samples     = sum(!is.na(mean_expr)),
      se            = ifelse(n_samples > 1, sd_of_means / sqrt(n_samples), NA_real_),
      ci95_low      = ifelse(n_samples > 1, mean_of_means - 1.96 * se, NA_real_),
      ci95_high     = ifelse(n_samples > 1, mean_of_means + 1.96 * se, NA_real_),
      .groups = "drop"
    )
  
  # auto y-limits from per-sample means
  computed_y_limits <- NULL
  if (is.null(y_limits) && isTRUE(y_auto)) {
    rng <- range(per_sample_summary$mean_expr, na.rm = TRUE)
    if (!all(is.finite(rng))) rng <- c(0, 1)
    span <- diff(rng)
    if (!is.finite(span) || span == 0) span <- ifelse(abs(rng[1]) > 0, abs(rng[1])*0.2, 1)
    lower <- rng[1] - span * y_margin
    upper <- rng[2] + span * y_margin
    if (lower == upper) upper <- lower + 1
    computed_y_limits <- c(lower, upper)
  } else if (!is.null(y_limits)) {
    computed_y_limits <- y_limits
  }
  
  # custom colors (optional)
  stage_levels <- levels(df$stage)
  stage_colors_used <- NULL
  if (!is.null(stage_colors)) {
    if (is.null(names(stage_colors))) {
      if (length(stage_colors) != length(stage_levels)) {
        stop("stage_colors must be named with stage levels, or length equal to number of stages.")
      }
      names(stage_colors) <- stage_levels
    }
    missing <- setdiff(stage_levels, names(stage_colors))
    if (length(missing) > 0) stop("stage_colors missing: ", paste(missing, collapse = ", "))
    stage_colors_used <- stage_colors[stage_levels]
  }
  
  # plot
  p <- ggplot() +
    # per-sample spaghetti
    geom_line(
      data = per_sample_summary,
      aes(x = time, y = mean_expr, group = interaction(stage, sample), color = stage),
      alpha = 0.35, linewidth = 0.7
    ) +
    # stage mean
    geom_line(
      data = per_stage_summary,
      aes(x = time, y = mean_of_means, color = stage, group = stage),
      linewidth = 1.4
    )
  
  if (show_points) {
    p <- p +
      geom_point(
        data = per_sample_summary,
        aes(x = time, y = mean_expr, color = stage),
        alpha = 0.6, size = 1.8,
        position = position_jitter(width = 0.02, height = 0)
      ) +
      geom_point(
        data = per_stage_summary,
        aes(x = time, y = mean_of_means, color = stage),
        size = 2.6
      )
  }
  
  if (ci) {
    p <- p +
      geom_ribbon(
        data = per_stage_summary,
        aes(x = time, ymin = ci95_low, ymax = ci95_high, fill = stage, group = stage),
        alpha = 0.15, inherit.aes = FALSE
      )
  }
  
  # scales & labels
  if (!is.null(stage_colors_used)) {
    p <- p +
      scale_color_manual(values = stage_colors_used, drop = FALSE, name = "Stage") +
      scale_fill_manual(values = stage_colors_used,  drop = FALSE, name = "Stage")
  }
  if (!is.null(computed_y_limits)) {
    p <- p + coord_cartesian(ylim = computed_y_limits)
  }
  p <- p +
    labs(
      x = "Time",
      y =  "Avg. Expression Level",
      color = "Stage", fill = "Stage",
      title = sprintf( gene)
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "right")
  
  out <- list(plot = p)
  if (return_data) {
    out$per_sample_summary <- per_sample_summary
    out$per_stage_summary  <- per_stage_summary
    out$computed_y_limits  <- computed_y_limits
    out$stage_colors_used  <- stage_colors_used
  }
  return(out)
}


#plotting
DefaultAssay(doi) <- "RNA"
DefaultAssay(doi_cut) <- "RNA"
DefaultAssay(mes) <- "RNA"
DefaultAssay(myelo) <- "RNA"


goi_use <- na.omit(go_scores$Growth.factor.activity)
goi_annotate <- na.omit(go_scores$Growth.factor.DEG)
my_heatmap(doi_cut,goi_use,goi_annotate)

goi_use <- na.omit(go_scores$Antioxidants)
goi_annotate <- na.omit(go_scores$Antioxidant.DEG)
my_heatmap(doi_cut,goi_use,goi_annotate)

goi_use <- na.omit(go_scores$ERK1.2signaling)
goi_annotate <- na.omit(go_scores$ERK.DEG)
my_heatmap(doi_cut,goi_use,goi_annotate)

goi_use <- na.omit(go_scores$Pro.inflammatory)
goi_annotate <- na.omit(go_scores$Pro.inflammatory)
my_heatmap(doi_cut,goi_use,goi_annotate)


goi_use <- na.omit(go_scores$cytokine.activity)
goi_annotate <- na.omit(go_scores$Pro.inflammatory)
my_heatmap(doi_cut,goi_use,goi_annotate)


goi_use <- na.omit(go_scores$cytokine.activity)
goi_annotate <- na.omit(go_scores$cytokine.activity.DEG)
my_heatmap(doi_cut,goi_use,goi_annotate)

goi_use <- na.omit(go_scores$cytokine.activity)
goi_annotate <- na.omit(go_scores$stade.wise.cytokine)
my_heatmap(doi_cut,goi_use,goi_annotate)

goi_annotate <- c(

)


goi_use <- na.omit(go_scores$collagen.fibril.organization)
goi_annotate <- na.omit(go_scores$collagen.fibril.organization.DEG)
my_heatmap(mes,goi_use,goi_annotate)






library(Seurat)
library(dplyr)
library(ggplot2)

koi <- c("Txnrd1","Mapk1","Map3k12","Il6","Tgfb1","Bdnf","Hdgf","Gdf11")
#koi <- na.omit(go_scores$Growth.factor.DEG)
DefaultAssay(doi_cut) <- "RNA"
res_doi_cut <- list()
for (i in koi) {
  res_doi_cut[[i]] <- avg_expression_over_time(
    seu = doi_cut,
    gene = i,
    assay = "RNA",
    slot = "data",
    sample_col = "sample",
    time_col   = "group",
    stage_col  = "stade",
    time_order = c("ft","1hpa","3hpa"),
    stage_order = c("E10.5","E12.5"),
    ci = TRUE,
    y_auto = TRUE,
    stage_colors = c("gold","red"),
    normalize_by_baseline = F,
    baseline_time = "tf",
    ratio = F)
}

koi <- c("Acta2","Ccn2","Col1a1","Col3a1","Lox")

DefaultAssay(mes) <- "RNA"
res_mes <- list()
for (i in koi) {
  res_mes[[i]] <- avg_expression_over_time(
    seu = mes,
    gene = i,
    assay = "RNA",
    slot = "data",
    sample_col = "sample",
    time_col   = "group",
    stage_col  = "stade",
    time_order = c("ft","1hpa","3hpa"),
    stage_order = c("E10.5","E12.5"),
    ci = TRUE,
    y_auto = TRUE,
    stage_colors = c("gold","red"),
    normalize_by_baseline = F,
    baseline_time = "tf",
    ratio = F)
}



p <- DotPlot(
  doi_cut,
  features = "Tgfb1",
  assay = "RNA",
  group.by = "cell_type",
  scale = TRUE,
  dot.scale = 5          # <-- controls how big dots can get (key!)
) + RotatedAxis()

p +
  scale_color_viridis_c(option = "D") +
  scale_size_continuous(
    limits = c(0, 100),                  # legend goes to 100
    breaks = c(0, 25, 50, 75, 100),
    range  = c(0.5, 6)
  ) +
  guides(
    size = guide_legend(override.aes = list(alpha = 1))  # cleaner legend dots
  ) +
  theme(
    legend.key.height = grid::unit(0.5, "cm"),
    legend.key.width  = grid::unit(0.5, "cm")
  ) +
  labs(color = "Scaled expression", size = "% expressed")

#####################################


s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes


RA_signaling <- c()

AEC_markers <- c()

Blastemal_markers <- c()

Morphogens <- c()

################# cell cycle scoring

supp_scores <- read.xlsx("D:/Gene sets for supplementary figures.xlsx",1)
s_genes <- na.omit(supp_scores$mouse.S.genes)
g2m_genes <- na.omit(supp_scores$mouse.G2M.genes)

DefaultAssay(doi_cut) <- "RNA"
doi_cut <- CellCycleScoring(doi_cut,g2m.features = g2m_genes, 
                                                 s.features = s_genes, set.ident = TRUE)

doi_cut$Phase <- factor(doi_cut$Phase, levels = c("G1","S","G2M"))
doi_cut$stade <- factor(doi_cut$stade, levels = c("E10.5","E12.5"))
#doi_cut$cc_stade <- paste(doi_cut$Phase,doi_cut$sample)
DimPlot(doi_cut,split.by = "Phase")

get_frequency <- function(x, y, z) {
  # Drop unused levels up front
  ct  <- droplevels(x@meta.data[[y]], drop = T)
  grp <- droplevels(x@meta.data[[z]], drop = T)
  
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

Idents(doi_cut) <- doi_cut$cell_type

Idents(doi_cut) <- doi_cut$sample
obj_oi <- subset(doi_cut, idents = c("E10.5 3hpa","E12.5 3hpa"))

Idents(obj_oi) <- obj_oi$cell_type
MESENCHYMES <- subset(obj_oi, idents = c("MESENCHYME_EARLY","MESENCHYME_LATE"))
PRRX1 <- subset(obj_oi, Prrx1 > 1)
MUSCLE <- subset(obj_oi, idents = c("MUSCLE_EARLY","MUSCLE_LATE"))
NCC <-subset(obj_oi, idents = c("FOXD3+SOX10+_NC/NCdC"))
ENDOTHELIUM <-subset(obj_oi, idents = c("ENDOTHELIUM"))
EPITHELIUM <-subset(obj_oi, idents = c("EPITHELIUM"))
NP <-subset(obj_oi, idents = c("NEURAL_PROGENITORS"))
MYELOID <-subset(obj_oi, idents = c("MYELOID"))


get_frequency(MESENCHYMES, "Phase", "stade")+ggtitle("Mesenchyme")+RotatedAxis()+ scale_fill_manual(values=c("lightblue", "violet","purple"))+NoLegend()
get_frequency(PRRX1, "Phase", "stade")+ggtitle("Prrx1+ Mesenchyme")+RotatedAxis()+ scale_fill_manual(values=c("lightblue", "violet","purple"))+NoLegend()
get_frequency(MUSCLE, "Phase", "stade")+ggtitle("Muscle")+RotatedAxis()+ scale_fill_manual(values=c("lightblue", "violet","purple"))+NoLegend()
get_frequency(NCC, "Phase", "stade")+ggtitle("NC/NCdC")+RotatedAxis()+ scale_fill_manual(values=c("lightblue", "violet","purple"))+NoLegend()
get_frequency(ENDOTHELIUM, "Phase", "stade")+ggtitle("Endothelium")+RotatedAxis()+ scale_fill_manual(values=c("lightblue", "violet","purple"))+NoLegend()
get_frequency(EPITHELIUM, "Phase", "stade")+ggtitle("Epithelium")+RotatedAxis()+ scale_fill_manual(values=c("lightblue", "violet","purple"))+NoLegend()
get_frequency(NP, "Phase", "stade")+ggtitle("Neural progenitors")+RotatedAxis()+ scale_fill_manual(values=c("lightblue", "violet","purple"))+NoLegend()
get_frequency(MYELOID, "Phase", "stade")+ggtitle("Immune cells")+RotatedAxis()+ scale_fill_manual(values=c("lightblue", "violet","purple"))+NoLegend()

VlnPlot(doi_cut, features = "Pdgfra",group.by = "cell_type", pt.size = 0)
  

