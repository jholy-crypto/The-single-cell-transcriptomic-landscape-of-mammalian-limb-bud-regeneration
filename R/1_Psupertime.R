#import libraries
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

##############################
#import properly annotated dataset
doi <- readRDS("D:/Mouse embryo limb blastema scRNAseq Data 2022/Cut12.5/filtered_feature_bc_matrix/full_dataset_psupertimed.rds")
DimPlot(doi, group.by = "cell_type_new")

##############################
#Run psupertime
psuper_cts <- c(levels(doi$cell_type_new))
group_col = "group"
group_levels <- c("ft","1hpa","3hpa")
assay_use <- "RNA"
scale_rows = T

#psupertime functions
.calc_clusters_dt <- function(hclust_obj, x_data, proj_dt, k=5) {
  clusters_dt = data.table::data.table(
    h_clust = stats::cutree(hclust_obj, k = k),
    symbol  = colnames(x_data)
  )
  clusters_dt[, N := .N, by = h_clust]
  
  temp_dt  = data.table::data.table(data.table::melt(x_data, varnames = c("cell_id","symbol")))
  temp_dt  = clusters_dt[temp_dt, on = "symbol"]
  means_dt = temp_dt[, .(mean = mean(value)), by = .(cell_id, h_clust)]
  means_dt = proj_dt[means_dt, on = "cell_id"]
  
  corrs_dt = means_dt[, .(cor = stats::cor(mean, psuper)), by = h_clust]
  data.table::setorder(corrs_dt, cor)
  corrs_dt[, clust := factor(seq_len(.N))]
  
  clusters_dt = corrs_dt[clusters_dt, on = "h_clust"]
  clusters_dt[, clust_label := factor(sprintf("%02d (%d genes)", clust, N))]
  clusters_dt[, h_clust := NULL]
  data.table::setorder(clusters_dt, clust, symbol)
  
  return(clusters_dt)
}
.make_plot_dt <- function(x_data, hclust_obj, proj_dt, clusters_dt) {
  plot_dt = data.table::data.table(data.table::melt(x_data, varnames = c("cell_id","symbol")))
  
  symbol_order = colnames(x_data)[hclust_obj$order]
  plot_dt[, symbol := factor(symbol, levels = symbol_order)]
  plot_dt[, cell_id := factor(cell_id, levels = proj_dt$cell_id)]
  
  plot_dt = clusters_dt[plot_dt, on = "symbol"]
  plot_dt = proj_dt[plot_dt, on = "cell_id"]
  return(plot_dt)
}
.make_col_vals <- function(y_labels, palette='RdBu') {
  n_labels = length(levels(y_labels))
  max_col  = 11
  if (n_labels == 1) {
    col_vals = RColorBrewer::brewer.pal(3, palette)[1]
  } else if (n_labels == 2) {
    col_vals = RColorBrewer::brewer.pal(3, palette)[-2]
  } else if (n_labels <= max_col) {
    col_vals = RColorBrewer::brewer.pal(n_labels, palette)
  } else {
    col_pal  = RColorBrewer::brewer.pal(max_col, palette)
    col_vals = grDevices::colorRampPalette(col_pal)(n_labels)
  }
  rev(col_vals)
}
plot_profiles_of_gene_clusters <- function(go_list, label_name='Ordered labels', palette='Set2') {
  plot_dt = go_list$plot_dt
  cuts_dt = go_list$cuts_dt
  
  means_dt = plot_dt[, .(value = mean(value)), by = .(psuper, clust_label)]
  col_vals = .make_col_vals(cuts_dt$label_input, palette)
  
  g = ggplot2::ggplot(means_dt) +
    ggplot2::geom_vline(data = cuts_dt, ggplot2::aes(xintercept = psuper, colour = label_input)) +
    ggplot2::scale_colour_manual(values = col_vals) +
    ggplot2::geom_smooth(colour = "black", span = 0.2, method = "loess",
                         ggplot2::aes(x = psuper, y = value)) +
    ggplot2::facet_grid(clust_label ~ ., scales = "free_y") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text = ggplot2::element_blank()) +
    ggplot2::labs(x = "psupertime", y = "z-scored gene expression", colour = label_name)
  
  n_cells = length(unique(plot_dt$cell_id))
  if (n_cells <= 2000) {
    rug_dt = unique(plot_dt[, .(psuper, cell_id)])
    g = g + ggplot2::geom_rug(data = rug_dt, sides = "b", alpha = 0.1, ggplot2::aes(x = psuper))
  }
  return(g)
}
psupertime_cluster_analysis <- function(psuper_obj, k = NULL, k_min = 2, k_max = 15, tol_frac = 0.02) {
  if (!requireNamespace("fastcluster", quietly = TRUE)) {
    stop("fastcluster not installed")
  }
  
  proj_dt = data.table::copy(psuper_obj$proj_dt)
  x_data  = data.table::copy(psuper_obj$x_data)
  
  rownames(x_data) <- sprintf("cell_%04d", 1:nrow(x_data))
  data.table::set(proj_dt, i = NULL, j = "cell_id", value = rownames(x_data))
  data.table::setorder(proj_dt, psuper)
  
  message("clustering genes")
  
  gene_dist  <- stats::dist(t(x_data))
  hclust_obj <- fastcluster::hclust(gene_dist, method = "complete")
  
  # Option A permissive silhouette k
  if (is.null(k)) {
    if (!requireNamespace("cluster", quietly = TRUE)) {
      message("cluster package not installed; falling back to k=5")
      k <- 5
    } else {
      n_genes <- ncol(x_data)
      ks <- seq.int(k_min, min(k_max, n_genes - 1))
      if (length(ks) < 1) {
        message("Not enough genes to choose k automatically; falling back to k=2")
        k <- 2
      } else {
        sil_avg <- vapply(ks, function(kk) {
          cl <- stats::cutree(hclust_obj, k = kk)
          if (length(unique(cl)) < 2) return(NA_real_)
          sil <- cluster::silhouette(cl, gene_dist)
          mean(sil[, "sil_width"], na.rm = TRUE)
        }, numeric(1))
        
        if (all(is.na(sil_avg))) {
          message("silhouette returned no valid values; falling back to k=5")
          k <- 5
        } else {
          best_s <- max(sil_avg, na.rm = TRUE)
          ok <- which(!is.na(sil_avg) & sil_avg >= best_s * (1 - tol_frac))
          k <- max(ks[ok])  # permissive: largest k among near-ties
          chosen_s <- sil_avg[match(k, ks)]
          message(sprintf(
            "auto-selected k=%d (best=%.3f; chosen=%.3f; tol=%.1f%%)",
            k, best_s, chosen_s, 100 * tol_frac
          ))
        }
      }
    }
  } else {
    if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 2) {
      stop("k must be NULL (auto) or a single numeric value >= 2")
    }
  }
  
  clusters_dt <- .calc_clusters_dt(hclust_obj, x_data, proj_dt, k)
  plot_dt     <- .make_plot_dt(x_data, hclust_obj, proj_dt, clusters_dt)
  
  # "go_list" but without go_results: keep cluster membership + plot_dt + cuts_dt
  go_list <- list(
    clusters_dt = clusters_dt,
    plot_dt     = plot_dt,
    cuts_dt     = data.table::copy(psuper_obj$cuts_dt),
    k           = k
  )
  
  return(go_list)
}
psupertime_please <- function(x, y, z) {
  COI_kinetics_stade <- subset(x, idents = y, subset = stade == z)
  
  # identities
  Idents(COI_kinetics_stade) <- COI_kinetics_stade[[group_col, drop = TRUE]]
  Idents(COI_kinetics_stade) <- COI_kinetics_stade$group
  
  COI_stade_oi <- subset(COI_kinetics_stade, idents = c("ft","1hpa","3hpa"))
  COI_stade_oi[[group_col]] <- factor(COI_stade_oi[[group_col, drop = TRUE]], levels = group_levels)
  
  DefaultAssay(COI_stade_oi) <- assay_use
  COI_stade_SCE <- as.SingleCellExperiment(COI_stade_oi, assay = assay_use)
  ord <- COI_stade_SCE[[group_col]]
  
  # DE
  DE_COI_1vs3_stade <- FindMarkers(COI_kinetics_stade, ident.1 = "3hpa", ident.2 = "1hpa",
                                   test.use = "MAST", min.pct = 0.20, assay = "RNA")
  DE_COI_1vs3_stade_sig <- subset(DE_COI_1vs3_stade, p_val_adj < 0.1)
  
  DE_COI_1vstf_stade <- FindMarkers(COI_kinetics_stade, ident.1 = "1hpa", ident.2 = "ft",
                                    test.use = "MAST", min.pct = 0.20, assay = "RNA")
  DE_COI_1vstf_stade_sig <- subset(DE_COI_1vstf_stade, p_val_adj < 0.1)
  
  DE_COI_3vstf_stade <- FindMarkers(COI_kinetics_stade, ident.1 = "3hpa", ident.2 = "ft",
                                    test.use = "MAST", min.pct = 0.20, assay = "RNA")
  DE_COI_3vstf_stade_sig <- subset(DE_COI_3vstf_stade, p_val_adj < 0.1)
  
  top_20_markers <- rownames(DE_COI_3vstf_stade_sig)[order(DE_COI_3vstf_stade_sig[["avg_log2FC"]],
                                                           decreasing = TRUE)][1:20]
  
  list_of_DEG <- c(rownames(DE_COI_1vstf_stade_sig),
                   rownames(DE_COI_3vstf_stade_sig),
                   rownames(DE_COI_1vs3_stade_sig))
  list_of_DEG <- make.unique(list_of_DEG)
  
  # psupertime model
  psuper_obj <- psupertime(COI_stade_SCE, ord, n_folds = 3, sel_genes = "list", gene_list = list_of_DEG)
  
  # cluster membership (no GO enrichment)
  go_list <- psupertime_cluster_analysis(psuper_obj, k = NULL, k_min = 2, k_max = 15, tol_frac = 0.02)
  
  # plots
  profiles_plot <- plot_profiles_of_gene_clusters(go_list)
  
  # add psupertime score back to Seurat
  stopifnot(!is.null(psuper_obj$proj_dt))
  stopifnot(all(c("cell_id","psuper") %in% colnames(psuper_obj$proj_dt)))
  ps_vec <- psuper_obj$proj_dt$psuper
  names(ps_vec) <- psuper_obj$proj_dt$cell_id
  
  COI_stade_oi$psupertime_01 <- ps_vec[colnames(COI_stade_oi)]
  rng <- range(COI_stade_oi$psupertime_01, na.rm = TRUE)
  COI_stade_oi$psupertime <- (COI_stade_oi$psupertime_01 - rng[1]) / (rng[2] - rng[1])
  
  # heatmap on DEG averages
  avg_list <- AverageExpression(
    COI_stade_oi,
    features = list_of_DEG,
    group.by = group_col,
    assays = assay_use,
    verbose = FALSE
  )
  avg_mat <- avg_list[[assay_use]]
  avg_mat <- avg_mat[, group_levels, drop = FALSE]
  plot_mat <- if (scale_rows) t(scale(t(avg_mat))) else avg_mat
  
  my_heatmap <- pheatmap::pheatmap(
    plot_mat,
    cluster_rows = TRUE, cluster_cols = FALSE,
    fontsize_row = 7,
    main = "psupertime top genes",
    color = viridis::viridis(256),
    show_rownames = FALSE
  )
  
  DEG_counts <- length(list_of_DEG)
  
  return(list(
    psupertime_res  = psuper_obj,
    Seurat_scored   = COI_stade_oi,
    my_heatmap      = my_heatmap,
    nDEG            = DEG_counts,
    go_list         = go_list,          # contains clusters_dt + plot_dt + cuts_dt (no go_results)
    profiles_plot   = profiles_plot
  ))
}

#psupertime hyperloop

Idents(doi) <- doi$cell_type_new
results_e10.5 <- list()
for (i in psuper_cts) {
  try(results_e10.5[[i]] <- psupertime_please(doi, i, "E10.5"))
}

results_e12.5 <- list()
for (i in psuper_cts){
  try(results_e12.5[[i]] <- psupertime_please(doi, i , "E12.5"))
}

#transfer_psupertime_values
seu_list <- list(results_e10.5[["MESENCHYME"]][["Seurat_scored"]],
                 results_e10.5[["EPITHELIUM"]][["Seurat_scored"]],
                 results_e10.5[["MUSCLE"]][["Seurat_scored"]],
                 results_e10.5[["ENDOTHELIUM"]][["Seurat_scored"]],
                 results_e10.5[["MYELOID"]][["Seurat_scored"]],
                 results_e12.5[["FOXD3+SOX10+_NC/NCdC"]][["Seurat_scored"]],
                 results_e12.5[["MESENCHYME"]][["Seurat_scored"]],
                 results_e12.5[["EPITHELIUM"]][["Seurat_scored"]],
                 results_e12.5[["MUSCLE"]][["Seurat_scored"]],
                 results_e12.5[["ENDOTHELIUM"]][["Seurat_scored"]],
                 results_e12.5[["MYELOID"]][["Seurat_scored"]])


stopifnot(exists("seu_list"))
stopifnot(exists("doi"))
stopifnot(is.list(seu_list))
stopifnot(inherits(doi, "Seurat"))


score_tbl <- bind_rows(lapply(seq_along(seu_list), function(i) {
  seu <- seu_list[[i]]
  if (!inherits(seu, "Seurat")) {
    stop(sprintf("seu_list[[%d]] is not a Seurat object", i))
  }
  
  md <- seu[[]]  # metadata as data.frame
  if (!"psupertime" %in% colnames(md)) {
    stop(sprintf("Object %d does not have metadata column 'psupertime'", i))
  }
  
  # Align psupertime with colnames(seu) (cell IDs)
  # (md rownames should already match colnames, but this is robust)
  pt <- md[colnames(seu), "psupertime", drop = TRUE]
  
  tibble(
    cell_id = colnames(seu),
    psupertime = as.numeric(pt),
    source_idx = i
  )
}))
score_tbl_agg <- score_tbl %>%
  group_by(cell_id) %>%
  summarise(psupertime = suppressWarnings(max(psupertime, na.rm = TRUE)),
            n_sources = n(),
            .groups = "drop") %>%
  mutate(psupertime = ifelse(is.infinite(psupertime), NA_real_, psupertime))


pt_vec <- score_tbl_agg$psupertime
names(pt_vec) <- score_tbl_agg$cell_id

doi <- AddMetaData(doi, metadata = pt_vec, col.name = "psupertime")

cat("Cells in doi:", ncol(doi), "\n")
cat("Cells with psupertime (non-NA):", sum(!is.na(doi$psupertime)), "\n")
cat("Matched cell IDs:", sum(names(pt_vec) %in% colnames(doi)), "\n")
cat("Unmatched score cell IDs:", sum(!names(pt_vec) %in% colnames(doi)), "\n")

# Show a few rows
print(head(doi[[]][, c("psupertime"), drop = FALSE]))
#saveRDS(doi, "D:/Mouse embryo limb blastema scRNAseq Data 2022/Cut12.5/filtered_feature_bc_matrix/full_dataset_psupertimed.rds")

results_e10.5[["MESENCHYME"]][["my_heatmap"]]
results_e12.5[["MESENCHYME"]][["my_heatmap"]]
results_e10.5[["MESENCHYME"]][["profiles_plot"]]
results_e12.5[["MESENCHYME"]][["profiles_plot"]]

results_e10.5[["MESENCHYME"]][["nDEG"]]


all_DEG_clusters_e10.5 <- list()
stade = "E10.5"
for ( i in names(results_e10.5)){
  res <- results_e10.5[[i]][["go_list"]][["clusters_dt"]]
  all_DEG_clusters_e10.5[[i]] <- res
  write.xlsx(res,paste0("D:/psupertime_clusters/",i,"_", stade,".xlsx"))
}


all_DEG_clusters_e12.5 <- list()
stade = "E12.5"
cells <- c("MESENCHYME","EPITHELIUM","MUSCLE","ENDOTHELIUM","MYELOID")
for ( i in cells){
  res <- results_e12.5[[i]][["go_list"]][["clusters_dt"]]
  all_DEG_clusters_e12.5[[i]] <- res
  write.xlsx(res,paste0("D:/psupertime_clusters/",i,"_", stade,".xlsx"))
}

res <- results_e12.5[["FOXD3+SOX10+_NC/NCdC"]][["go_list"]][["clusters_dt"]]
write.xlsx(res,paste0("D:/psupertime_clusters/","FOXD3+SOX10+_NC_", stade,".xlsx"))

######################

library(data.table)
library(ggplot2)


out_dir <- "D:/psupertime plots/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

deg_counts <- sapply(results_e10.5, function(x) {
  if (is.null(x) || is.null(x[["nDEG"]])) NA_integer_ else x[["nDEG"]]
})
deg_counts <- deg_counts[!is.na(deg_counts)]

deg_dt <- data.table(
  cell_type = names(deg_counts),
  nDEG = as.integer(deg_counts)
)

# decreasing order (top at top after flipping)
deg_dt <- deg_dt[order(nDEG)]
deg_dt[, cell_type := factor(cell_type, levels = cell_type)]  # keep this order

p <- ggplot(deg_dt, aes(x = cell_type, y = nDEG)) +
  geom_col(fill = "gold") +
  coord_flip() +
  labs(x = NULL, y = "nDEGs", title = NULL) +
  theme_bw()

ggplot2::ggsave(
  filename = file.path(out_dir, paste0("E10.5", "_profiles.png")),
  plot = p,
  width = 3, height = 4, units = "in",
  dpi = 300
)



deg_counts <- sapply(results_e12.5, function(x) {
  if (is.null(x) || is.null(x[["nDEG"]])) NA_integer_ else x[["nDEG"]]
})
deg_counts <- deg_counts[!is.na(deg_counts)]

deg_dt <- data.table(
  cell_type = names(deg_counts),
  nDEG = as.integer(deg_counts)
)

# decreasing order (top at top after flipping)
deg_dt <- deg_dt[order(nDEG)]
deg_dt[, cell_type := factor(cell_type, levels = cell_type)]  # keep this order

p <- ggplot(deg_dt, aes(x = cell_type, y = nDEG)) +
  geom_col(fill = "red") +
  coord_flip() +
  labs(x = NULL, y = "nDEGs", title = NULL) +
  theme_bw()

ggplot2::ggsave(
  filename = file.path(out_dir, paste0("E12.5", "_profiles.png")),
  plot = p,
  width = 4, height = 4, units = "in",
  dpi = 300
)



for (ct in names(results_e10.5)) {
  res <- results_e10.5[[ct]]
  if (is.null(res)) next
  
  # ---------- pheatmap: my_heatmap ----------
  hm <- res[["my_heatmap"]]
  if (!is.null(hm) && !is.null(hm$gtable)) {
    png(file.path(out_dir, paste0(ct,"_E10.5", "_heatmap.png")),
        width = 700, height = 1500, res = 300)
    grid::grid.newpage()
    grid::grid.draw(hm$gtable)
    dev.off()
  }
  
  # ---------- ggplot: profiles_plot ----------
  p <- res[["profiles_plot"]]
  if (!is.null(p)) {
    ggplot2::ggsave(
      filename = file.path(out_dir, paste0(ct,"_E10.5", "_profiles.png")),
      plot = p,
      width = 3, height = 4, units = "in",
      dpi = 300
    )
  }
}


# helper to make safe filenames on Windows/macOS/Linux
safe_name <- function(x) {
  x <- gsub("[/\\\\:*?\"<>|]", "_", x)  # replace forbidden filename chars
  x <- gsub("\\s+", "_", x)            # spaces -> _
  x
}

for (ct in names(results_e12.5)) {
  res <- results_e12.5[[ct]]
  if (is.null(res)) next
  
  ct_file <- safe_name(ct)
  
  # ---------- pheatmap: my_heatmap ----------
  hm <- res[["my_heatmap"]]
  if (!is.null(hm) && !is.null(hm$gtable)) {
    fn <- file.path(out_dir, paste0(ct_file,"_E12.5", "_heatmap.png"))
    png(fn, width = 700, height = 1500, res = 300)
    grid::grid.newpage()
    grid::grid.draw(hm$gtable)
    dev.off()
  }
  
  # ---------- ggplot: profiles_plot ----------
  p <- res[["profiles_plot"]]
  if (!is.null(p)) {
    fn <- file.path(out_dir, paste0(ct_file,"_E12.5", "_profiles.png"))
    ggplot2::ggsave(filename = fn, plot = p,
                    width = 3, height = 4, units = "in", dpi = 300)
  }
}
