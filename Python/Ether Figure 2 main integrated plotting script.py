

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
adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e10.5_pp_scv_model_annotated.h5ad")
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

##################### Run functions first

######################
#set figure params
plt.rcParams["axes.titlesize"] = 20
plt.rcParams["axes.labelsize"] = 18
plt.rcParams["xtick.labelsize"] = 16
plt.rcParams["ytick.labelsize"] = 16   
#scv.set_figure_params()

#set variables
dim_vars = ['Meis1','Meis2','Hoxd13','Hoxa13','Shh','Msx1','Shox2',"subpopulations"]
stream_vars = ['Msx1',"latent_time"]
fraction_vars = ['Meis1','Meis2','Hoxd13','Hoxa13','Shh','Msx1','Shox2']
vln_vars = ["latent_time"]
overlay_vars = ['ft','1hpa','3hpa','uncut']
score_sets_3D = [["proximo_distal_score", "proliferative_score", "stress_score"],["progenitor_score", "chondro_score", "CT_score"],]


adata
#Dim_plots
layer = "Ms"
for gene in dim_vars:
    sc.pl.embedding(adata, basis = "bc_UMAP", color = gene,  size = 100, show = False, cmap = "viridis", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")

#Stream_plots
for gene in stream_vars:
    scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color=gene, add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="black", layer = "Ms", title = gene)
    scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color=gene, add_margin=0.15, alpha = 1, size = 100,cmap = "viridis", arrow_color ="orange", layer = "Ms", title = gene)

#Fraction_plots
for gene in fraction_vars:
    plot_positive_fraction(adata, gene, order = ['ft','1hpa','3hpa','uncut'])

#VlnPlots

for gene in vln_vars:
    seaborn_violin(adata, "latent_time", order = ['ft','1hpa','3hpa','uncut'])

for gene in vln_vars:
    seaborn_violin_lt(adata, "latent_time", order = ['ft','1hpa','3hpa','uncut'])


#Featureplot overlay

for gene in overlay_vars:
    plot_group_on_velocity_stream(adata, group_name=gene,group_col="group")


#Heatmap
groupby = "group"   
genes = ["Meis1","Meis2","Shh","Hoxd13","Hoxa13"]
genes_distal = score_gene_sets["distal"]

adata_cut = adata[adata.obs['group'].isin(['ft','1hpa','3hpa'])].copy()

mp = sc.pl.matrixplot(adata_cut,var_names=genes_distal,groupby="group",standard_scale="var",return_fig=True,swap_axes= True,figsize= (2,3))
mp.legend(show=False)
mp.show()



#3D Plots


for score_cols in score_sets_3D:
    fig = plot_3d_cluster_scores(
        adata,
        score_cols=score_cols,
        group_col="subpopulations"
    )


#Heatmap of reordered top likelihood
scv.set_figure_params()
top_genes = adata.var['fit_likelihood'].sort_values(ascending=False).index[:100]
scv.pl.heatmap(adata, var_names=top_genes, sortby='latent_time', col_color='subpopulations', n_convolve= 100,figsize=(10, 5),)



top_genes_list = top_genes.tolist()
enr = sc.queries.enrich(
    top_genes_list,
    org="mmusculus",
    gprofiler_kwargs={"sources": ["GO:BP"]}
)

# GO:BP enrichment with g:Profiler through Scanpy
enr = sc.queries.enrich(
    top_genes,
    org="mmusculus",
    gprofiler_kwargs={"sources": ["GO:BP"]}
)

# basic filtering for plotting
df = enr.copy()
df2 = df.query("term_size >= 10 and term_size <= 300").copy()
plot_enrichment_bar(df2, color = "darkgreen")  
