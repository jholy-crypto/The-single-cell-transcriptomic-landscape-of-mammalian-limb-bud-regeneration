# -*- coding: utf-8 -*-
"""
Created on Tue Sep 29 11:56:59 2026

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


# ============================================================
# LOAD DATA
# ============================================================

adata = sc.read_loom("D:/Transcriptomic data/RNA velocity/Loom_annotated_objects/cell_specific_matrix/all_mesenchymes.loom")

# adata = sc.read_h5ad(
#     r"Z:/Jholy/my python objects/adata_e12.5_prrx1.h5ad"
# )
# ============================================================
# CELL FILTERING
# ============================================================
adata = adata[adata.obs["nCount_RNA"] > 2000].copy()
# ============================================================
# KEEP ONLY VELOCITY LAYERS
# ============================================================
adata.layers = {
    k: adata.layers[k]
    for k in ["spliced", "unspliced"]
    if k in adata.layers
}
# ============================================================
# ADD BATCH METADATA
# ============================================================
sample_to_batch = {
    "tf": "run1",
    "1hpa": "run1",
    "3hpa": "run2",
    "uncut": "run2"
}

adata.obs["batch"] = (
    adata.obs["group"]
    .map(sample_to_batch)
    .astype("category")
)


# ============================================================
# BLACKLIST AMBIENT RNA GENES
# ============================================================

genes_to_ignore = set(
    pd.read_csv(
        r"D:/Mouse embryo limb blastema scRNAseq Data 2022/"
        r"soup_profiles_gene_symbols_manual/"
        r"top200_ambient_genes_present_in_all_samples_symbols.csv"
    )
    .iloc[:, 0]
    .dropna()
    .astype(str)
)

adata = adata[
    :, ~adata.var_names.isin(genes_to_ignore)
].copy()


# ============================================================
# PROTECT ORIGINAL COUNT LAYERS
# ============================================================

adata.layers["spliced_counts"] = (
    adata.layers["spliced"].copy()
)

adata.layers["unspliced_counts"] = (
    adata.layers["unspliced"].copy()
)


# ============================================================
# PREPROCESSING
# ============================================================

# Use spliced counts as X
adata.X = adata.layers["spliced"].copy()


# Filter genes using both spliced and unspliced counts
scv.pp.filter_genes(
    adata,
    min_shared_counts=15
)


# Normalize spliced and unspliced layers
scv.pp.normalize_per_cell(adata)


# Store normalized expression with all remaining genes
# before HVG subsetting
adata.raw = adata.copy()


# ============================================================
# HIGHLY VARIABLE GENES
# ============================================================

# IMPORTANT CHANGE:
# use the preserved RAW spliced counts
# with seurat_v3, which expects counts

sc.pp.highly_variable_genes(
    adata,
    layer="spliced_counts",
    flavor="seurat_v3",
    n_top_genes=2000,
    subset=False
)

print(
    "Number of HVGs:",
    adata.var["highly_variable"].sum()
)


# Subset to the selected HVGs
adata = adata[
    :, adata.var["highly_variable"]
].copy()


print(adata)


adata.layers["spliced_norm"]   = adata.layers["spliced"].copy()#store the normalised spliced
adata.layers["unspliced_norm"] = adata.layers["unspliced"].copy()#store the normalised unspliced
adata.X = adata.layers["spliced_norm"].copy()

sc.pp.log1p(adata)
#scv.pp.log1p(adata)#modifies only active X (spliced normalised)

adata.layers["spliced_norm_log1p"] = adata.X.copy()#store the normalised log1p spliced

#Run momments
adata.X = adata.layers["spliced_norm_log1p"].copy()#ensure activation of spliced norm log1p
scv.pp.moments(adata, n_pcs=40, n_neighbors=30, use_highly_variable= True)#computes PCA on the active X (log1p spliced)

#dimensional reduction
sc.tl.umap(adata)
adata.obsm["neighbors_UMAP"] = adata.obsm["X_umap"].copy()
sc.pl.umap(adata)


scv.tl.recover_dynamics(adata)#On HVG since subsetting was performed
#store dynamics
adata.write_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_all_stages_pp_scv_model.h5ad")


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
import igraph
import leidenalg
import anndata
import anndata
import h5py
import scanpy as sc

from anndata._io.specs.registry import _REGISTRY
from anndata._io.specs import IOSpec

@_REGISTRY.register_read(h5py.Dataset, IOSpec("null", "0.1.0"))
def read_null(elem, *, _reader):
    return None



adata = sc.read_h5ad(r"Z:/Jholy/IR/other/my python objects/adata_prrx1_all_stages_pp_scv_model.h5ad")
adata.obs["group"] = adata.obs["group"].cat.rename_categories({"tf": "ft"})
#create a copy
adata_full = adata.copy()

#continue velocity computation with adata
scv.tl.velocity(adata, mode="dynamical")
scv.tl.velocity_graph(adata)
scv.pl.velocity_graph(adata, basis='neighbors_UMAP',color ="sample")
#find roots before doing latent time
###integration / batch correction
import bbknn
#bbknn.bbknn(adata, batch_key= "batch", n_pcs= 40, neighbors_within_batch= 10)
bbknn.bbknn(adata, batch_key= "batch", n_pcs= 40, neighbors_within_batch= 8)
sc.tl.umap(adata)
adata.obsm["bc_UMAP"] = adata.obsm["X_umap"].copy()
sc.tl.leiden(adata, resolution = 0.7)



sc.set_figure_params(dpi=600, dpi_save=1200, figsize=(6, 4))

sc.pl.embedding(adata, basis="bc_UMAP", color="leiden", size=50, show=False).set(xlabel="UMAP1", ylabel="UMAP2"); plt.show()
sc.pl.embedding(adata, basis="bc_UMAP", color="stade", size=50, show=False).set(xlabel="UMAP1", ylabel="UMAP2"); plt.show()



sc.pl.embedding(adata, basis = "bc_UMAP", color = ["Msx1"], layer = "Ms", size =100, show=False).set(xlabel="UMAP1", ylabel="UMAP2"); plt.show()
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["Hoxd13"], layer = "Ms", size =100, show=False).set(xlabel="UMAP1", ylabel="UMAP2"); plt.show()


ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Msx1", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()
ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Hoxd13", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()
ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Meis2", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()
ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Shox2", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()

ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Top2a", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()
ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Mki67", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()

ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Elavl4", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()
ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Tubb3", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()
ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Spon1", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()
ax = sc.pl.embedding(adata, basis="bc_UMAP", color="App", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()

ax = sc.pl.embedding(adata, basis="bc_UMAP", color="Pax3", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()
ax = sc.pl.embedding(adata, basis="bc_UMAP", color="App", layer="Ms", size=100, show=False); ax.set(xlabel="UMAP1", ylabel="UMAP2"); cb = ax.collections[0].colorbar; cb.set_ticks([]); cb.ax.set_title("Max", fontsize=10, fontweight="bold"); cb.ax.set_xlabel("Min", fontsize=10, fontweight="bold"); plt.show()


adata

adata




###############################

#roots are defined as the score from the top50 most correlated genes with Msx1 (progenitor scores)
#find correlated geneset across all cells
x = adata.to_df(layer="spliced")  # or layer=None / "Ms"
df_genes_msx1 = x.corrwith(x["Msx1"], method = "pearson").drop("Msx1").nlargest(50)
genes_025 = df_genes_msx1[df_genes_msx1.abs() >= 0.25]
genes_final = genes_025.index.to_list()
#scoring
sc.tl.score_genes(adata, genes_final, score_name="progenitor_score", use_raw=False)
#average progenitor score per leiden cluster
cluster_scores = adata.obs.groupby("leiden")["progenitor_score"].mean()
ax = adata.obs.groupby("leiden")["progenitor_score"].mean().sort_values().plot.bar(rot=95, color="black", title="Average progenitor score per Leiden cluster"); ax.set_xlabel("Leiden cluster"); ax.set_ylabel("Average progenitor score")
sc.pl.embedding(adata, basis = "bc_UMAP", color = "progenitor_score")
#create mask of top 5% percentile and top cluster membership
mask = adata.obs["leiden"].astype(str).isin(["10"])
thr = adata.obs.loc[mask, "progenitor_score"].quantile(0.95)
adata.obs["root_cells_0.95"] = (mask & (adata.obs["progenitor_score"] >= thr)).astype(int)
sc.pl.embedding(adata, basis = "bc_UMAP", color = "root_cells_0.95")
int_data = adata.copy()
#transfer membership and integration embedding 
adata_full.obs["leiden"] = adata.obs["leiden"].reindex(adata.obs_names)
adata_full.obsm["X_bc_UMAP"] = adata[adata_full.obs_names].obsm["bc_UMAP"].copy()
adata_full.obs["root_cells_0.95"] = adata.obs["root_cells_0.95"].reindex(adata_full.obs_names).fillna(0).astype(int)
adata_full.obs["progenitor_score"] = adata.obs["progenitor_score"].reindex(adata_full.obs_names)

#continue velocity with annotated_data_full
adata = adata_full.copy()
#compute latent time
scv.tl.velocity(adata, mode="dynamical")
scv.tl.velocity_graph(adata)
scv.tl.latent_time(adata, root_key= "root_cells_0.95")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["latent_time"], layer = "Ms")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["Msx1"], layer = "Ms")

scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ['latent_time'], cmap = "viridis", size = 200, alpha = 0.8, sort_order = True)



scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ['leiden'], cmap = "viridis", size = 200, alpha = 0.8, sort_order = True, layer = "Ms")
scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ["root_cells_0.95"], cmap = "viridis", size = 200, alpha = 1, sort_order = True, layer = "Ms")
scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ["Hoxd13"], cmap = "viridis", size = 200, alpha = 1, sort_order = True, layer = "Ms")
scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ["Shh"], cmap = "viridis", size = 200, alpha = 1, sort_order = True, layer = "Ms")
scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ["Msx1"], cmap = "viridis", size = 200, alpha = 1, sort_order = True, layer = "Ms")


adata.write_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e12.5_pp_scv_model_annotated.h5ad")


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

adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e12.5_pp_scv_model_annotated.h5ad")

import matplotlib.pyplot as plt; plt.grid(False)
sc.set_figure_params(figsize=(7,5))
scv.set_figure_params()
#clusters
sc.pl.embedding(adata, basis = "bc_UMAP", color = "leiden", layer = 'Ms', size = 100)
#Msx1 expression
sc.pl.embedding(adata, basis = "bc_UMAP", color = "Msx1", layer = "Ms", size = 100)
#progenitor score plot
sc.pl.dotplot(adata, var_names=genes_final, groupby="leiden", dendrogram=True)
sc.pl.embedding(adata, basis = "bc_UMAP", color = "progenitor_score", layer = "Ms", size = 100)
#barplots
ax = adata.obs.groupby("leiden")["progenitor_score"].mean().sort_values().plot.bar(rot=95, color="black", title="Average progenitor score per Leiden cluster"); ax.set_xlabel("Leiden cluster"); ax.set_ylabel("Average progenitor score"); ax.grid(False)
#root_cells
adata.obs["highlight"] = np.where(adata.obs["root_cells_0.95"].astype(bool), "root", "other"); sc.pl.embedding(adata[np.argsort(adata.obs["root_cells_0.95"].astype(bool))].copy(), basis="bc_UMAP",title = "Root_cells" ,color="highlight", palette={"other": "lightgray", "root": "purple"}, size=100)
#latent time
sc.pl.embedding(adata, basis = "bc_UMAP", color = "latent_time", layer = "Ms", size = 100)
#streamlineplot
scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ['latent_time'], cmap = "viridis", size = 50, alpha = 0.8, sort_order = True, add_margin=0.15)
#latent time distribution across samples
sns.violinplot(data=adata.obs[["group","latent_time"]].dropna(), x="group", y="latent_time", order=["ft","1hpa","3hpa","uncut"], hue="group", palette= "Set1", dodge=False, legend=False).grid(False)
scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color="latent_time", add_margin=0.15)
#streamlines with genes of interest
scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ['Hoxd13'],arrow_color = "orange", cmap = "viridis", size = 200, alpha = 0.8, sort_order = True, add_margin=0.15, layer = "spliced_norm_log1p", title = "Hoxd13")
scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ['Shh'],arrow_color = "orange", cmap = "viridis", size = 200, alpha = 0.8, sort_order = True, add_margin=0.15, layer = "spliced_norm_log1p", title = "Shh")
scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ['Msx1'],arrow_color = "orange", cmap = "viridis", size = 200, alpha = 0.8, sort_order = True, add_margin=0.15, layer = "spliced_norm_log1p", title = "Msx1")
#embedding plots 
sc.pl.embedding(adata, basis = "bc_UMAP", color = "progenitor_score", layer = "Ms", size = 100, cmap = "viridis")
sc.pl.embedding(adata, basis = "bc_UMAP", color = "progenitor_score", layer = "Ms", size = 100, cmap = "viridis")





gene = "Hoxd13"
sample_key = "sample"

samples = adata.obs[sample_key].cat.categories \
    if hasattr(adata.obs[sample_key], "cat") \
    else adata.obs[sample_key].unique()

fig, axes = plt.subplots(
    1,
    len(samples),
    figsize=(5 * len(samples), 4),
    squeeze=False
)

for ax, sample in zip(axes.flat, samples):
    adata_sub = adata[adata.obs[sample_key] == sample]

    sc.pl.umap(
        adata_sub,
        color=gene,
        layer="spliced",
        ax=ax,
        show=False,
        title=str(sample),
        frameon=False
    )

plt.tight_layout()
plt.show()


sc.pl.umap(
    adata_sub,
    color=gene,
    layer="spliced",
    ax=ax,
    show=False,
    title=str(sample),
    frameon=False
)

