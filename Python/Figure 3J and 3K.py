
#import libraries 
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
import mygene

adata = sc.read_h5ad(r"Z:/Jholy/IR/other/my python objects/adata_ncc_pp.h5ad")
adata = sc.read_h5ad(r"Z:/Jholy/IR/other/my python objects/adata_ncc_pp_scv_model_5000hvg.h5ad")
adata

cut_ncc = adata[adata.obs["sample"].isin(["E10.5 uncut","E10.5 3hpa"])].copy()
cut_ncc_e125 = adata[adata.obs["sample"].isin(["E12.5 uncut","E12.5 3hpa"])].copy()
cut_all = adata[adata.obs["sample"].isin(["E10.5 uncut","E10.5 3hpa","E12.5 uncut","E12.5 3hpa"])].copy()
###########################
sc.set_figure_params(figsize=(4, 5), frameon=False)


import pandas as pd
import scanpy as sc

desired_order = ["E10.5 uncut","E10.5 3hpa"]   # put your sample names here
desired_order_e125 = ["E12.5 uncut","E12.5 3hpa"]   # put your sample names here
desired_order_all = ["E10.5 uncut","E10.5 3hpa","E12.5 uncut","E12.5 3hpa"]   # put your sample names here



cut_all.obs["sample"] = pd.Categorical(cut_all.obs["sample"],categories=desired_order_all,ordered=True)
cut_ncc.obs["sample"] = pd.Categorical(cut_ncc.obs["sample"],categories=desired_order,ordered=True)
cut_ncc_e125.obs["sample"] = pd.Categorical(cut_ncc_e125.obs["sample"],categories=desired_order_e125,ordered=True)

sc.pl.violin(cut_ncc,groupby="sample",keys="NCC_score",size=0, palette=["pink", "red"],show=False,).grid(False)
sc.pl.violin(cut_ncc,groupby="sample",keys="SCP_score",size=0, palette=["pink", "red"],show=False,).grid(False)

sc.pl.violin(cut_ncc_e125,groupby="sample",keys="NCC_score",size=0, palette=["pink", "red"],show=False,).grid(False)
sc.pl.violin(cut_ncc_e125,groupby="sample",keys="SCP_score",size=0, palette=["pink", "red"],show=False,).grid(False)

sc.set_figure_params(figsize=(6, 5), frameon=False)

sc.pl.violin(cut_all,groupby="sample",keys="NCC_score",size=0, palette=["pink", "red"],show=False,).grid(False)
sc.pl.violin(cut_all,groupby="sample",keys="SCP_score",size=0, palette=["pink", "red"],show=False,).grid(False)



###########################

import scanpy as sc

# 1) DE for 3hpa vs uncut
sc.tl.rank_genes_groups(cut_ncc,groupby="sample", groups=["E10.5 3hpa"],reference="E10.5 uncut",method="wilcoxon",key_added="de_3hpa_vs_uncut")
# 2) DE for uncut vs 3hpa
sc.tl.rank_genes_groups(cut_ncc,groupby="sample",groups=["E10.5 uncut"],reference="E10.5 3hpa",method="wilcoxon",key_added="de_uncut_vs_3hpa")
# 3) Get top genes from each result
n_top = 10
g1 = sc.get.rank_genes_groups_df(cut_ncc,group="E10.5 3hpa",key="de_3hpa_vs_uncut")
g2 = sc.get.rank_genes_groups_df(cut_ncc,group="E10.5 uncut",key="de_uncut_vs_3hpa")
# optional filtering
g1 = g1[(g1["pvals"] < 0.05) & (g1["logfoldchanges"] > 0)]
g2 = g2[(g2["pvals"] < 0.05) & (g2["logfoldchanges"] > 0)]
genes = {
    "3hpa": g1["names"].head(n_top).tolist(),
    "uncut": g2["names"].head(n_top).tolist(),
}
# 4) Plot both gene sets in one dotplot
sc.pl.dotplot(cut_ncc,var_names=genes,groupby="sample",
              categories_order=["E10.5 uncut", "E10.5 3hpa"],figsize= (7,3))


# divergent GO barplot

sample_markers = sc.get.rank_genes_groups_df(cut_ncc, group = "E10.5 3hpa")
sample_markers_s = sample_markers[(sample_markers["pvals"] < 0.05)].copy()

# split genes by direction
up_genes = sample_markers_s.query("logfoldchanges > 0" )["names"].dropna().tolist()
down_genes = sample_markers_s.query("logfoldchanges < 0")["names"].dropna().tolist()

# run enrichment separately
enr_up = sc.queries.enrich(up_genes,org="mmusculus",gprofiler_kwargs={"sources": ["GO:BP"]})

enr_down = sc.queries.enrich(down_genes,org="mmusculus",gprofiler_kwargs={"sources": ["GO:BP"]})

df_up = enr_up.query("term_size >= 10 and term_size <= 300").copy()
df_down = enr_down.query("term_size >= 10 and term_size <= 300").copy()
    
plot_diverging_go_grouped(df_left=df_down,df_right=df_up,top=5,left_title="",right_title="",left_color="darkblue",right_color="darkred")

####################################################


#set figure params
plt.rcParams["axes.titlesize"] = 20
plt.rcParams["axes.labelsize"] = 18
plt.rcParams["xtick.labelsize"] = 16
plt.rcParams["ytick.labelsize"] = 16   
scv.set_figure_params()
adata
#Dim_plots
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'leiden',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Alcam',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Dct',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Gap43',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Vim',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Col1a2',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Col3a1',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Col18a1',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Top2a',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Col3a1',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Serpine2',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Itga4',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Sox8',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Mpz',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Gap43',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Rgcc',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Prrx1',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")


sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Egr1',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Egr2',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

sc.pl.embedding(adata, basis = "bc_UMAP", color = 'SCP_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

sc.pl.embedding(adata, basis = "bc_UMAP", color = 'SCP_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

