# -*- coding: utf-8 -*-
"""
Created on Mon Mar 30 18:19:59 2026

@author: Djouad
"""

import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.sparse import issparse
import scvelo as scv
import cellrank as cr
import seaborn as sns
from scipy.sparse import csr_matrix
from scipy.stats import f_oneway, mannwhitneyu, ks_2samp
from scipy.interpolate import UnivariateSpline
import warnings
import scipy.sparse as sp
import inspect
import bbknn

#import_full_data_set_unfiltered
adata_full = adata.copy()
adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e12.5_pp.h5ad")
#transfer_dim_reduction
#transfer membership and integration embedding 




adata = adata[adata.obs["nCount_RNA"] > 2000].copy()


adata.layers = {k: adata.layers[k] for k in ["spliced", "unspliced"] if k in adata.layers}
#add batch metadata
sample_to_batch = {"tf": "run1","1hpa": "run1","3hpa": "run2","uncut": "run2"}
adata.obs["batch"] = adata.obs["group"].map(sample_to_batch).astype("category")

#black list ambient RNA
genes_to_ignore = set(pd.read_csv(r"D:/Mouse embryo limb blastema scRNAseq Data 2022/soup_profiles_gene_symbols_manual/top200_ambient_genes_present_in_all_samples_symbols.csv").iloc[:, 0].dropna().astype(str))
adata = adata[:, ~adata.var_names.isin(genes_to_ignore)].copy()

# protect original layers
adata.layers["spliced_counts"]   = adata.layers["spliced"].copy()
adata.layers["unspliced_counts"] = adata.layers["unspliced"].copy()
#preprocessing
adata.X = adata.layers["spliced"].copy()
#scv.pp.filter_genes(adata, min_shared_counts=15) #uses both spliced and unspliced
scv.pp.normalize_per_cell(adata)#normalizes both spliced and unspliced
adata.raw = adata.copy()   # stores normalized gene expression (X and var) for later plotting
scv.pp.filter_genes_dispersion(adata, n_top_genes=2000, subset= False) #select HVG 
adata.layers["spliced_norm"]   = adata.layers["spliced"].copy()#store the normalised spliced
adata.layers["unspliced_norm"] = adata.layers["unspliced"].copy()#store the normalised unspliced
adata.X = adata.layers["spliced_norm"].copy()
scv.pp.log1p(adata)#modifies only active X (spliced normalised)
adata.layers["spliced_norm_log1p"] = adata.X.copy()#store the normalised log1p spliced

#Run momments
adata.X = adata.layers["spliced_norm_log1p"].copy()#ensure activation of spliced norm log1p
scv.pp.moments(adata, n_pcs=40, n_neighbors=30, use_highly_variable= True)#computes PCA on the active X (log1p spliced)

#dimensional reduction
sc.tl.umap(adata)
adata.obsm["neighbors_UMAP"] = adata.obsm["X_umap"].copy()
sc.pl.umap(adata)

#red_transfer
adata.obs["leiden"] = adata_full.obs["leiden"].reindex(adata_full.obs_names)
adata.obsm["X_bc_UMAP"] = adata_full[adata.obs_names].obsm["X_bc_UMAP"].copy()

#save
adata.obs["group"] = adata.obs["group"].cat.rename_categories({"tf": "ft"})
adata.write_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e12.5_pp_for_plotting.h5ad")


import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.sparse import issparse
import scvelo as scv
import cellrank as cr
import seaborn as sns
from scipy.sparse import csr_matrix
from scipy.stats import f_oneway, mannwhitneyu, ks_2samp
from scipy.interpolate import UnivariateSpline
import warnings
import scipy.sparse as sp
import inspect
import bbknn



#plot_adata.write_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e12.5_pp_plot_adata.h5ad")

adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e12.5_pp_plot_adata.h5ad")
#adata_full = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e12.5_pp_scv_model_annotated.h5ad")


plt.rcParams["axes.titlesize"] = 20
plt.rcParams["axes.labelsize"] = 18
plt.rcParams["xtick.labelsize"] = 16
plt.rcParams["ytick.labelsize"] = 16   
#scv.set_figure_params()

#set variables
dim_vars = ['Meis1','Meis2','Hoxd13','Hoxa13','Shh','Msx1','Shox2']
stream_vars = ['Msx1',"latent_time","Shox2","Top2a","Hoxd13",'Pcna']
fraction_vars = ['Meis1','Meis2','Hoxd13','Hoxa13','Shh','Msx1','Shox2','Top2a','Pcna']
vln_vars = ["latent_time"]
overlay_vars = ['ft','1hpa','3hpa','uncut']
score_sets_3D = [["proximo_distal_score", "proliferative_score", "stress_score"],["progenitor_score", "chondro_score", "CT_score"],]

#Dim_plots
layer = "Ms"
for gene in dim_vars:
    sc.pl.embedding(adata, basis = "bc_UMAP", color = gene,  size = 100, show = False, cmap = "viridis", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")

#Fraction_plots
for gene in fraction_vars:
    plot_positive_fraction(adata, gene, order = ['ft','1hpa','3hpa','uncut'])

#Stream_plots
for gene in stream_vars:
    scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color=gene, add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="black", layer = "Ms", title = gene)
    scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color=gene, add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="orange", layer = "Ms", title = gene)

#VlnPlots
for gene in vln_vars:
    seaborn_violin(adata, "latent_time", order = ['ft','1hpa','3hpa','uncut'])

#Featureplot overlay
for gene in overlay_vars:
    plot_group_on_velocity_stream(adata, group_name=gene,group_col="group")


scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color="Aurkb", add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="orange", layer = "Ms", title = "Aurkb")



#########################

#transfer code

import numpy as np
import scipy.sparse as sp

import scvelo as scv

# same cells, but maybe different order
common_cells = target.obs_names.intersection(source.obs_names)

plot_adata = target[common_cells].copy()
source_sub = source[common_cells].copy()

# force identical cell order
source_sub = source_sub[plot_adata.obs_names].copy()

# copy velocity graph info
for key in ["velocity_graph", "velocity_graph_neg", "velocity_params"]:
    if key in source_sub.uns:
        try:
            plot_adata.uns[key] = source_sub.uns[key].copy()
        except AttributeError:
            plot_adata.uns[key] = source_sub.uns[key]

# copy neighbor graph if needed
for key in ["distances", "connectivities"]:
    if key in source_sub.obsp:
        plot_adata.obsp[key] = source_sub.obsp[key].copy()

# optional: copy latent time or other cell-level annotations
for key in ["latent_time", "root_cells", "end_points", "velocity_self_transition"]:
    if key in source_sub.obs:
        plot_adata.obs[key] = source_sub.obs[key].copy()

# optional: if source already has projected velocity on the embedding
for key in source_sub.obsm.keys():
    if key.startswith("velocity_"):
        plot_adata.obsm[key] = source_sub.obsm[key].copy()
        
        
scv.pl.velocity_embedding_stream(plot_adata, basis="bc_UMAP", color="Hoxd13", add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="orange", layer = "Ms")


scv.pl.velocity_embedding_stream(plot_adata, basis="bc_UMAP", color="leiden", add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="orange")

