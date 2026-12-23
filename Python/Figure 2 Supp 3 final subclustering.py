# -*- coding: utf-8 -*-
"""
Created on Mon May 25 18:54:15 2026

@author: Djouad
"""

# -*- coding: utf-8 -*-
"""
Created on Tue Mar 10 14:45:53 2026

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


#import integrated/ scored/ annotated data
adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e10.5_pp_scv_model_annotated_final.h5ad")
#import scores 
df = pd.read_excel("Z:\Jholy\my python objects\my python genesets/score_gene_sets.xlsx")

score_gene_sets = {
    col: df[col].dropna().tolist()
    for col in df.columns
}
  
score_cols = [
    f"{cat}_score"
    for cat in score_gene_sets
    if f"{cat}_score" in adata.obs.columns
]

######################
#set figure params
plt.rcParams["axes.titlesize"] = 20
plt.rcParams["axes.labelsize"] = 18
plt.rcParams["xtick.labelsize"] = 16
plt.rcParams["ytick.labelsize"] = 16   
#scv.set_figure_params()

#set variables
dim_vars = ["leiden","Msx1","Shox2","progenitor_score", "Top2a", "proliferative_score",
            "Fos","stress_score","Meis1","proximal_score","Col1a1","CT_score",
            "Col2a1","chondro_score","distal_score", "subpopulations","root_cells_0.95"]
stream_vars = ['Shox2',"latent_time","subpopulations"]

score_sets_3D = [["proximo_distal_score", "proliferative_score", "stress_score"],["progenitor_score", "chondro_score", "CT_score"],]


#########################
layer = "Ms"

for gene in dim_vars:
    sc.pl.embedding(adata, basis = "bc_UMAP", color = gene,  size = 100, show = False, cmap = "viridis", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")

#Stream_plots
for gene in stream_vars:
    scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color=gene, add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="black", layer = "Ms", title = gene)
    scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color=gene, add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="orange", layer = "Ms", title = gene)
   

########################
#heatmap of groupwise scores

import scanpy as sc
import matplotlib.pyplot as plt

#groupby = "leiden"
groupby = "subpopulations"
keys_to_remove = {'progenitor_Msx1', 'progenitor_Shox2'}
filtered_score_gene_sets = {k: v for k, v in score_gene_sets.items() if k not in keys_to_remove}
adata.obs[groupby] = adata.obs[groupby].astype("category")

all_genes = [g for genes in filtered_score_gene_sets.values() for g in genes]
sc.tl.dendrogram(adata, groupby=groupby, var_names=all_genes)
mp = sc.pl.matrixplot(adata,var_names=filtered_score_gene_sets,groupby=groupby,dendrogram=True,standard_scale="var",cmap="viridis",figsize=(10, 2),return_fig=True,show=False)
axes = mp.get_axes()

# hide individual gene names on every axis that might carry them
for ax in axes.values():
    ax.set_xticklabels([])
    ax.tick_params(axis="x", which="both", bottom=False, top=False, labelbottom=False)

plt.show()


##########################
#3D plotting (cluster-wise)

for score_cols in score_sets_3D:
    fig = plot_3d_cluster_scores(
        adata,
        score_cols=score_cols,
        group_col="leiden"
    )



##########################
#barplots
ax = adata.obs.groupby("leiden")["progenitor_score"].mean().sort_values().plot.bar(rot=95, color="black", title="Average progenitor score per Leiden cluster"); ax.set_xlabel("Leiden cluster"); ax.set_ylabel("Average progenitor score"); ax.grid(False)
#root_cells
adata.obs["highlight"] = np.where(adata.obs["root_cells_0.95"].astype(bool), "root", "other"); sc.pl.embedding(adata[np.argsort(adata.obs["root_cells_0.95"].astype(bool))].copy(), basis="bc_UMAP",title = "Root_cells" ,color="highlight", palette={"other": "lightgray", "root": "purple"}, size=100,show=False).set(xlabel="UMAP1", ylabel="UMAP2")
#latent time
sc.pl.embedding(adata, basis = "bc_UMAP", color = "latent_time", layer = "Ms", size = 100,cmap = "viridis", show = False).set(xlabel="UMAP1", ylabel="UMAP2")
adata.obs["highlight"] = np.where(adata.obs["root_cells_0.95"].astype(bool), "root", "other"); scv.pl.velocity_embedding_stream(adata[np.argsort(adata.obs["root_cells_0.95"].astype(bool))].copy(), basis="bc_UMAP",title = "Root_cells" ,color="highlight",alpha = 1, palette={"other": "lightgray", "root": "purple"}, size=100,show=False).set(xlabel="UMAP1", ylabel="UMAP2")
scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color=gene, 
                                 add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", 
                                 arrow_color ="black", layer = "Ms", title = gene)
   
