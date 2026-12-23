####################### import libraries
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

################## define functions

old_plot_pseudotime_heatmap <- function(
  seu,
  genes,
  pseudotime_col = "psupertime",
  assay = NULL,
  slot = "data",
  cells_use = NULL,
  n_convolve = 100,        # set 0 or 1 for no smoothing
  n_cells = NULL,          # optionally downsample ordered cells for speed
  cap_quantile = 0.99,
  zscore_rows = TRUE
) {
  if (is.null(assay)) assay <- DefaultAssay(seu)
  md <- seu[[]]
  
  if (!pseudotime_col %in% colnames(md)) {
    stop(sprintf("'%s' not found in seu@meta.data", pseudotime_col))
  }
  
  if (is.null(cells_use)) cells_use <- colnames(seu)
  cells_use <- intersect(cells_use, colnames(seu))
  
  md2 <- md[cells_use, , drop = FALSE]
  ok <- !is.na(md2[[pseudotime_col]])
  cells_use <- rownames(md2)[ok]
  if (length(cells_use) < 2) stop("Not enough cells with non-NA pseudotime to plot.")
  
  md2 <- md2[cells_use, , drop = FALSE]
  
  ord <- order(md2[[pseudotime_col]])
  cells_ord <- rownames(md2)[ord]
  pt <- md2[[pseudotime_col]][ord]
  
  # optional downsample after ordering
  if (!is.null(n_cells) && length(cells_ord) > n_cells) {
    idx <- unique(round(seq(1, length(cells_ord), length.out = n_cells)))
    cells_ord <- cells_ord[idx]
    pt <- pt[idx]
  }
  
  genes <- intersect(genes, rownames(seu[[assay]]))
  if (length(genes) == 0) stop("None of the provided genes are in the Seurat object.")
  
  mat <- GetAssayData(seu, assay = assay, slot = slot)[genes, cells_ord, drop = FALSE]
  mat <- as.matrix(mat)
  
  # smoothing (rolling mean) along ordered cells
  if (!is.null(n_convolve) && n_convolve > 1) {
    k <- as.integer(n_convolve)
    filt <- rep(1 / k, k)
    
    mat <- t(apply(mat, 1, function(x) as.numeric(stats::filter(x, filt, sides = 2))))
    
    # fill edge NAs
    for (i in seq_len(nrow(mat))) {
      x <- mat[i, ]
      if (anyNA(x)) {
        nn <- which(!is.na(x))
        if (length(nn) == 0) next
        first <- nn[1]
        last  <- nn[length(nn)]
        if (first > 1) x[1:(first - 1)] <- x[first]
        if (last < length(x)) x[(last + 1):length(x)] <- x[last]
        mat[i, ] <- x
      }
    }
  }
  
  # cap extremes
  cap <- as.numeric(stats::quantile(mat, probs = cap_quantile, na.rm = TRUE))
  mat[mat > cap] <- cap
  
  # z-score per gene
  if (isTRUE(zscore_rows)) {
    mat <- t(scale(t(mat)))
    mat[is.na(mat)] <- 0
  }
  
  # ---- TOP annotation: psupertime in viridis ----
  pt_range <- range(pt, na.rm = TRUE)
  vir_cols <- viridisLite::viridis(256, option = "D", direction = 1)
  pt_fun <- circlize::colorRamp2(
    seq(pt_range[1], pt_range[2], length.out = length(vir_cols)),
    vir_cols
  )
  
  top_anno <- HeatmapAnnotation(
    psupertime = pt,
    col = list(psupertime = pt_fun),
    annotation_name_side = "left",
    show_legend = TRUE
  )
  
  Heatmap(
    mat,
    name = if (zscore_rows) "z_score" else slot,
    top_annotation = top_anno,
    show_column_names = FALSE,
    show_row_names = FALSE,
    cluster_columns = FALSE,
    cluster_rows = TRUE,
    use_raster = TRUE
  )
}

plot_pseudotime_heatmap <- function(
  seu,
  genes,
  pseudotime_col = "psupertime",
  assay = NULL,
  slot = "data",
  cells_use = NULL,
  n_convolve = 100,        # set 0 or 1 for no smoothing
  n_cells = NULL,          # optionally downsample ordered cells for speed
  cap_quantile = 0.99,
  zscore_rows = TRUE
) {
  if (is.null(assay)) assay <- DefaultAssay(seu)
  md <- seu[[]]
  
  if (!pseudotime_col %in% colnames(md)) {
    stop(sprintf("'%s' not found in seu@meta.data", pseudotime_col))
  }
  
  if (is.null(cells_use)) cells_use <- colnames(seu)
  cells_use <- intersect(cells_use, colnames(seu))
  
  md2 <- md[cells_use, , drop = FALSE]
  ok <- !is.na(md2[[pseudotime_col]])
  cells_use <- rownames(md2)[ok]
  if (length(cells_use) < 2) stop("Not enough cells with non-NA pseudotime to plot.")
  
  md2 <- md2[cells_use, , drop = FALSE]
  
  ord <- order(md2[[pseudotime_col]])
  cells_ord <- rownames(md2)[ord]
  pt <- md2[[pseudotime_col]][ord]
  
  # optional downsample after ordering
  if (!is.null(n_cells) && length(cells_ord) > n_cells) {
    idx <- unique(round(seq(1, length(cells_ord), length.out = n_cells)))
    cells_ord <- cells_ord[idx]
    pt <- pt[idx]
  }
  
  genes <- intersect(genes, rownames(seu[[assay]]))
  if (length(genes) == 0) stop("None of the provided genes are in the Seurat object.")
  
  mat <- GetAssayData(seu, assay = assay, slot = slot)[genes, cells_ord, drop = FALSE]
  mat <- as.matrix(mat)
  
  # smoothing (rolling mean) along ordered cells
  if (!is.null(n_convolve) && n_convolve > 1) {
    k <- as.integer(n_convolve)
    filt <- rep(1 / k, k)
    
    mat <- t(apply(mat, 1, function(x) as.numeric(stats::filter(x, filt, sides = 2))))
    
    # fill edge NAs
    for (i in seq_len(nrow(mat))) {
      x <- mat[i, ]
      if (anyNA(x)) {
        nn <- which(!is.na(x))
        if (length(nn) == 0) next
        first <- nn[1]
        last  <- nn[length(nn)]
        if (first > 1) x[1:(first - 1)] <- x[first]
        if (last < length(x)) x[(last + 1):length(x)] <- x[last]
        mat[i, ] <- x
      }
    }
  }
  
  # cap extremes
  cap <- as.numeric(stats::quantile(mat, probs = cap_quantile, na.rm = TRUE))
  mat[mat > cap] <- cap
  
  # z-score per gene (genes are rows here, so do it BEFORE transpose)
  if (isTRUE(zscore_rows)) {
    mat <- t(scale(t(mat)))
    mat[is.na(mat)] <- 0
  }
  
  # ---- INVERT: cells become rows, genes become columns ----
  mat_t <- t(mat)
  
  # annotation now belongs to ROWS (cells), not columns
  pt_range <- range(pt, na.rm = TRUE)
  vir_cols <- viridisLite::viridis(256, option = "D", direction = 1)
  pt_fun <- circlize::colorRamp2(
    seq(pt_range[1], pt_range[2], length.out = length(vir_cols)),
    vir_cols
  )
  
  left_anno <- HeatmapAnnotation(
    psupertime = pt,
    col = list(psupertime = pt_fun),
    annotation_name_side = "top",
    show_legend = TRUE,
    which = "row"
  )
  
  Heatmap(
    mat_t,
    name = if (zscore_rows) "z_score" else slot,
    left_annotation = left_anno,
    show_column_names = FALSE,  # genes
    show_row_names = FALSE,     # cells
    cluster_columns = TRUE,     # genes (optional; matches old cluster_rows)
    cluster_rows = F,       # cells are ordered by pseudotime; don't cluster
    use_raster = TRUE,
    show_column_dend = T
  )
}

run_go <- function(gene_list,
                   universe_genes = NULL,
                   organism_db,
                   keytype = c("SYMBOL","ENSEMBL"),
                   ont = c("BP","MF","CC"),
                   p_cutoff = 0.05,
                   q_cutoff = 0.1,
                   min_gs_size = 10,
                   max_gs_size = 500) {
  
  keytype <- match.arg(keytype)
  ont <- match.arg(ont)
  
  gene_list <- unique(na.omit(gene_list))
  if (!is.null(universe_genes)) universe_genes <- unique(na.omit(universe_genes))
  
  # map to ENTREZ (GO tools commonly use Entrez)
  gene_df <- bitr(gene_list,
                  fromType = keytype,
                  toType   = "ENTREZID",
                  OrgDb    = organism_db)
  
  if (nrow(gene_df) == 0) stop("No genes could be mapped to ENTREZID. Check keytype/organism.")
  
  gene_entrez <- unique(gene_df$ENTREZID)
  
  universe_entrez <- NULL
  if (!is.null(universe_genes)) {
    uni_df <- bitr(universe_genes,
                   fromType = keytype,
                   toType   = "ENTREZID",
                   OrgDb    = organism_db)
    universe_entrez <- unique(uni_df$ENTREZID)
  }
  
  ego <- enrichGO(
    gene          = gene_entrez,
    universe      = universe_entrez,
    OrgDb         = organism_db,
    keyType       = "ENTREZID",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cutoff,
    qvalueCutoff  = q_cutoff,
    minGSSize     = min_gs_size,
    maxGSSize     = max_gs_size,
    readable      = TRUE
  )
  
  ego
}


genes_for_term <- function(ego, go_id = NULL, description_contains = NULL) {
  res <- as.data.frame(ego)
  if (nrow(res) == 0) stop("No enriched terms in this result.")
  
  if (!is.null(go_id)) {
    hit <- res %>% filter(ID == go_id)
  } else if (!is.null(description_contains)) {
    hit <- res %>% filter(grepl(description_contains, Description, ignore.case = TRUE))
  } else {
    stop("Provide either go_id or description_contains.")
  }
  
  if (nrow(hit) == 0) stop("No term matched your query.")
  
  # geneID is a "/"-separated string of gene symbols (because readable=TRUE)
  genes <- unique(unlist(strsplit(hit$geneID[1], "/")))
  list(term_row = hit[1, ], genes = genes)
}

parse_genes <- function(x) unique(strsplit(as.character(x), "/", fixed = TRUE)[[1]])

safe_filename <- function(x, max_len = 120) {
  x <- gsub("[/\\\\:*?\"<>|]", "_", x)   # Windows-illegal chars
  x <- gsub("\\s+", "_", x)             # spaces -> _
  x <- gsub("_+", "_", x)               # collapse _
  x <- str_sub(x, 1, max_len)           # keep it short
  x
}

wrap_ylab <- function(x, width = 40) {
  paste(strwrap(x, width = width), collapse = "\n")
}

GO_max <- function(x){
  my_results <- read.xlsx(paste0("D:/psupertime_clusters/",x,"_",stade,".xlsx"),1)
  gene_list_1 <- my_results[my_results$clust == 1,]$symbol
  gene_list_2 <- my_results[my_results$clust == 2,]$symbol
  ego_bp_1 <- run_go(gene_list_1,universe = universe_genes, org.Mm.eg.db, keytype="SYMBOL", ont="BP")
  ego_bp_2 <- run_go(gene_list_2,universe = universe_genes, org.Mm.eg.db, keytype="SYMBOL", ont="BP")
  res_1 <- as.data.frame(ego_bp_1)
  res_2 <- as.data.frame(ego_bp_2)
  write.xlsx(res_1, paste0("D:/psupertime_clusters/",x,"_",stade,"_cluster_1.xlsx"))
  write.xlsx(res_2, paste0("D:/psupertime_clusters/",x,"_",stade,"_cluster_2.xlsx"))
}

psupertime_like_matrix <- function(
  seu,
  genes = NULL,                 # NULL -> use VariableFeatures if sel="hvg"
  sel = c("hvg", "all", "custom"),
  assay = "RNA",
  slot = "data",                # "data" (lognorm), "counts", or "scale.data"
  min_expression = 0.01,        # proportion of cells with expr > 0
  smooth = TRUE,
  k = 10,
  scale_genes = TRUE,
  verbose = TRUE
) {
  sel <- match.arg(sel)
  
  if (!"psupertime" %in% colnames(seu@meta.data)) {
    stop("No metadata column named 'psupertime' found in Seurat object.")
  }
  
  # choose genes
  if (sel == "hvg") {
    genes_use <- Seurat::VariableFeatures(seu, assay = assay)
    if (length(genes_use) == 0) stop("No VariableFeatures found. Run FindVariableFeatures() or set sel='all'/'custom'.")
  } else if (sel == "all") {
    genes_use <- rownames(seu[[assay]])
  } else { # custom
    if (is.null(genes) || length(genes) == 0) stop("For sel='custom', provide a non-empty 'genes' vector.")
    genes_use <- intersect(genes, rownames(seu[[assay]]))
    if (length(genes_use) == 0) stop("None of the provided genes were found in the chosen assay.")
  }
  
  # expression matrix: genes x cells
  expr <- Seurat::GetAssayData(seu, assay = assay, slot = slot)
  expr <- expr[genes_use, , drop = FALSE]
  
  # filter by expressed-in-enough-cells (>0)
  if (!is.null(min_expression) && min_expression > 0) {
    expressed_prop <- Matrix::rowMeans(expr > 0)
    keep <- expressed_prop >= min_expression
    expr <- expr[keep, , drop = FALSE]
    if (verbose) message("Kept ", sum(keep), " genes after min_expression filter (", min_expression, ").")
  }
  
  # transpose to cells x genes
  x <- t(as.matrix(expr))
  
  # drop zero SD genes
  sds <- apply(x, 2, stats::sd)
  keep_sd <- sds > 0 & !is.na(sds)
  x <- x[, keep_sd, drop = FALSE]
  if (verbose) message("Kept ", sum(keep_sd), " genes after removing zero-variance genes.")
  
  # psupertime-style smoothing: correlation kNN per cell, then average neighbors
  if (smooth) {
    if (verbose) message("Smoothing (correlation kNN, k=", k, ") ...")
    # cell-cell correlation (cells x cells)
    cor_mat <- stats::cor(t(x), method = "pearson")  # cor between cells
    n <- nrow(x)
    
    # for each cell, take top k neighbors excluding itself
    nn_idx <- lapply(seq_len(n), function(i) {
      ord <- order(cor_mat[i, ], decreasing = TRUE)
      ord <- ord[ord != i]
      head(ord, k)
    })
    
    x_s <- matrix(NA_real_, nrow = n, ncol = ncol(x))
    for (i in seq_len(n)) {
      idx <- nn_idx[[i]]
      x_s[i, ] <- colMeans(x[idx, , drop = FALSE])
    }
    rownames(x_s) <- rownames(x)
    colnames(x_s) <- colnames(x)
    x <- x_s
  }
  
  # scale per gene (z-score)
  if (scale_genes) {
    if (verbose) message("Scaling genes (z-score per gene) ...")
    x <- scale(x)
    # scale() returns matrix with attributes; keep dimnames
    x <- as.matrix(x)
  }
  
  return(x)  # cells x genes
}

################################ import data
doi <- readRDS("D:/Mouse embryo limb blastema scRNAseq Data 2022/Cut12.5/filtered_feature_bc_matrix/full_dataset_psupertimed.rds")
doi <- ScaleData(doi,features = rownames(doi[["RNA"]]),verbose = FALSE, assay = "RNA")
ct_doi <- subset(doi, subset = stade == "E10.5" & group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")

DefaultAssay(ct_doi) <- "RNA"
FeatureScatter(ct_doi, feature1 = "psupertime", feature2 = "Fos", group.by = "group", 
               slot = "scale.data",
               cols = "Set2")+
  geom_smooth(method = "loess", se = F, color = "black") +
  labs(title = NULL, subtitle = NULL) +
  theme(plot.title = element_blank(),
        plot.subtitle = element_blank())
#################################
ct_doi <- subset(doi, subset = stade == "E10.5" & group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")

my_results <- read.xlsx("D:/psupertime_clusters/MESENCHYME_E10.5.xlsx",1)
genes <- my_results$symbol
old_plot_pseudotime_heatmap(seu = ct_doi, genes = genes, n_convolve = 50)
plot_pseudotime_heatmap(seu = ct_doi, genes = genes, n_convolve = 50)

################################
ct_doi <- subset(doi, subset = stade == "E12.5" & group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")

my_results <- read.xlsx("D:/psupertime_clusters/MESENCHYME_E12.5.xlsx",1)
genes <- my_results$symbol
old_plot_pseudotime_heatmap(seu = ct_doi, genes = genes, n_convolve = 200)
plot_pseudotime_heatmap(seu = ct_doi, genes = genes, n_convolve = 200)


###############################  GO enrichment
counts <- GetAssayData(doi, assay = "RNA", slot = "counts")
universe_genes <- rownames(counts)[Matrix::rowSums(counts > 0) >= 10]
my_results <- read.xlsx("D:/psupertime_clusters/MESENCHYME_E10.5.xlsx",1)

cell_types = levels(doi$cell_type_new)

stade = "E10.5"

for (i in cell_types){
  try(GO_max(i))
}

stade = "E12.5"

for (i in cell_types){
  try(GO_max(i))
}


##################################  loop for score plots across psupertime

#ct_doi <- subset(doi, subset = stade == "E10.5" & group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")
ct_doi <- subset(doi, subset = stade == "E12.5" & group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")
DefaultAssay(ct_doi) <- "RNA"
#res <- read.xlsx("D:/psupertime_clusters/MESENCHYME_E10.5_cluster_1.xlsx",1)
#res <- read.xlsx("D:/psupertime_clusters/MESENCHYME_E10.5_cluster_2.xlsx",1)
#res <- read.xlsx("D:/psupertime_clusters/MESENCHYME_E12.5_cluster_1.xlsx",1)
res <- read.xlsx("D:/psupertime_clusters/MESENCHYME_E12.5_cluster_2.xlsx",1)

ct_clust = "MESENCHYME_E12.5_cluster_2"

topN <- 300
outdir <- paste0("D:/psupergo_new/",ct_clust)
dir.create(outdir, showWarnings = FALSE)


# ---- TOP 30 GO TERMS (by adjusted p-value) ----
res_top <- res[order(res$p.adjust, decreasing = FALSE), ][seq_len(min(topN, nrow(res))), ]

# ---- LOOP: add score + plot + save ----
plots <- vector("list", nrow(res_top))

for (i in seq_len(nrow(res_top))) {
  go_id   <- as.character(res_top$ID[i])
  go_desc <- as.character(res_top$Description[i])
  
  genes_i <- parse_genes(res_top$geneID[i])
  genes_i <- intersect(genes_i, rownames(ct_doi))  # keep only genes present
  
  # skip if too few genes found
  if (length(genes_i) < 2) {
    message("Skipping ", go_id, " (", go_desc, "): <2 genes found in object")
    next
  }
  
  # AddModuleScore name base (kept short; Seurat will append "1")
  score_base <- paste0("GO_", sprintf("%02d", i))
  ct_doi <- AddModuleScore(
    object   = ct_doi,
    features = list(genes_i),
    name     = score_base,
    assay    = "RNA",
    slot     = "data"
  )
  
  score_col <- paste0(score_base, "1")
  
  # Plot: score vs psupertime
  p <- FeatureScatter(
    ct_doi,
    feature1 = "psupertime",
    feature2 = score_col,
    group.by = "group",
    cols   = "Set2") +
    geom_smooth(method = "loess", se = FALSE, color = "black") +
    labs(
      title = wrap_ylab(go_desc, 35),
      subtitle = NULL,
      y = NULL  # <-- wrapped y label
    ) + NoLegend()+
    scale_x_continuous(expand = expansion(mult = c(0, 0.1)))+
    scale_x_continuous(expand = expansion(mult = c(0.1, 0.1)))
    
  
  plots[[i]] <- p
  
  # Filename includes GO ID + GO term name
  fn <- paste0(
    sprintf("%02d", i), "_",
    safe_filename(go_id), "_",
    safe_filename(go_desc),
    ".png"
  )
  
  ggsave(
    filename = file.path(outdir, fn),
    plot     = p,
    width    = 5, height = 4, dpi = 300
  )
}


##########################################################################################

limb_top11 <- c("Bmpr1a", "Ctnnb1", "Lef1", "Lrp6", "Ptch1",
                "Tbx2", "Tbx3", "Tgfb2", "Rarb", "Pitx2", "Fbn2")
response_to_tgfb <- c("Smad4", "Rock1", "Rock2", "Zeb1", "Zeb2", "Dab2", "Pmepa1", "Trim33")


#ct_doi <- subset(doi, subset = stade == "E10.5" & group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")
ct_doi <- subset(doi, subset = stade == "E12.5" & group == c("ft","1hpa","3hpa") & cell_type_new == "MESENCHYME")
DefaultAssay(ct_doi) <- "RNA"
my_results <- read.xlsx("D:/psupertime_clusters/MESENCHYME_E12.5.xlsx",1)
genes <- my_results$symbol

psu_doi <- psupertime_like_matrix(ct_doi, genes = genes, sel = "custom", 
                                  assay = "RNA", slot = "data",min_expression = 0.01,        # proportion of cells with expr > 0
                                  smooth = TRUE,k = 10,scale_genes = TRUE,verbose = TRUE) 


mat_gxc <- t(psu_doi)

ct_doi[["psupertime_proc"]] <- Seurat::CreateAssayObject(data = mat_gxc)
DefaultAssay(ct_doi) <- "psupertime_proc"

limb_top11 <- c("Bmpr1a", "Ctnnb1", "Lef1", "Lrp6", "Ptch1",
                "Tbx2", "Tbx3", "Tgfb2", "Rarb", "Pitx2", "Fbn2")

goi <- "Lef1"
FeatureScatter(ct_doi, feature1 = "psupertime", feature2 = goi, group.by = "group", 
               cols = "Set2")+
  geom_smooth(method = "loess", se = F, color = "black") +
  labs(title = goi, subtitle = NULL, y =NULL) +NoLegend()+
  scale_x_continuous(expand = expansion(mult = c(0, 0.1)))+
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.1)))


response_to_tgfb <- c("Smad4", "Rock1", "Rock2", "Zeb1", "Zeb2", "Dab2", "Pmepa1", "Trim33")

goi <- "Trim33"
FeatureScatter(ct_doi, feature1 = "psupertime", feature2 = goi, group.by = "group", 
               cols = "Set2")+
  geom_smooth(method = "loess", se = F, color = "black") +
  labs(title = goi, subtitle = NULL, y =NULL) +NoLegend()+
  scale_x_continuous(expand = expansion(mult = c(0, 0.1)))+
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.1)))
