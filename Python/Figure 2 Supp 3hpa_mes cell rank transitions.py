# -*- coding: utf-8 -*-
"""
Created on Tue Mar 10 17:07:51 2026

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

adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e10.5_pp_scv_3hpa_annotated_model.h5ad")

adata.obs["group"] = adata.obs["group"].cat.rename_categories({"tf": "ft"})
#create a copy
adata_full = adata.copy()

#continue velocity computation with adata
scv.tl.velocity(adata, mode="dynamical")
scv.tl.velocity_graph(adata)
scv.pl.velocity_graph(adata, basis='umap',color ="sample")
scv.set_figure_params()

sc.pl.embedding(adata, basis = "umap", color = ["Hoxd13"])


#find roots before doing latent time
#sc.tl.umap(adata)
adata.obsm["bc_UMAP"] = adata.obsm["X_umap"].copy()
sc.tl.leiden(adata, resolution = 2)
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["leiden"])
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["Msx1"], layer = "Ms")

#roots are defined as the score from the top50 most correlated genes with Msx1 (progenitor scores)
#find correlated geneset across all cells
x = adata.to_df(layer="Ms")  # or layer=None / "Ms"
df_genes_msx1 = x.corrwith(x["Msx1"], method = "spearman").nlargest(20)
genes_025_msx1 = df_genes_msx1[df_genes_msx1.abs() >= 0.5]
genes_final_msx1 = genes_025_msx1.index.to_list()

df_genes_shox2 = x.corrwith(x["Shox2"], method = "spearman").nlargest(20)
genes_025_shox2 = df_genes_shox2[df_genes_shox2.abs() >= 0.5]
genes_final_shox2 = genes_025_shox2.index.to_list()


#scoring
sc.tl.score_genes(adata, genes_final_msx1, score_name="msx1_score", use_raw=False)
sc.tl.score_genes(adata, genes_final_shox2, score_name="shox2_score", use_raw=False)

sc.pl.embedding(adata, basis = "bc_UMAP", color = ["msx1_score"], layer = "Ms")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["shox2_score"], layer = "Ms")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["leiden"], layer = "Ms")


adata.obs["progenitor_score"] = (adata.obs["msx1_score"] + adata.obs["shox2_score"]) / 2

#average progenitor score per leiden cluster
cluster_scores = adata.obs.groupby("leiden")["progenitor_score"].mean()
ax = adata.obs.groupby("leiden")["progenitor_score"].mean().sort_values().plot.bar(rot=95, color="black", title="Average progenitor score per Leiden cluster"); ax.set_xlabel("Leiden cluster"); ax.set_ylabel("Average progenitor score")
sc.pl.embedding(adata, basis = "bc_UMAP", color = "progenitor_score")
#create mask of top 5% percentile and top cluster membership
mask = adata.obs["leiden"].astype(str).isin(["11"])
thr = adata.obs.loc[mask, "progenitor_score"].quantile(0.95)
adata.obs["root_cells_0.95"] = (mask & (adata.obs["progenitor_score"] >= thr)).astype(int)
sc.pl.embedding(adata, basis = "bc_UMAP", color = "root_cells_0.95", cmap = "viridis")
int_data = adata.copy()
#transfer membership and integration embedding 
adata_full.obs["leiden"] = adata.obs["leiden"].reindex(adata.obs_names)
adata_full.obsm["X_bc_UMAP"] = adata[adata_full.obs_names].obsm["bc_UMAP"].copy()
adata_full.obs["root_cells_0.95"] = adata.obs["root_cells_0.95"].reindex(adata_full.obs_names).fillna(0).astype(int)
adata_full.obs["progenitor_score"] = adata.obs["progenitor_score"].reindex(adata_full.obs_names)


adata = adata_full.copy()
#compute latent time
scv.tl.velocity(adata, mode="dynamical")
scv.tl.velocity_graph(adata)
scv.tl.latent_time(adata, root_key= "root_cells_0.95")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["latent_time"], layer = "Ms", cmap = "viridis")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["Msx1"], use_raw=True, cmap = "viridis")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["Shox2"], use_raw=True, cmap = "viridis")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["Hoxd13"], use_raw=True, cmap = "viridis")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["Shox2"], use_raw=True, cmap = "viridis")



adata.write_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e10.5_pp_scv_3hpa_annotated_model.h5ad")

#####################################################################################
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
import scanpy as sc


adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e10.5_pp_scv_3hpa_annotated_model.h5ad")


sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")
sc.pl.embedding(adata, basis = "bc_UMAP", color = ["leiden"], use_raw=True)


################################
enr = sc.queries.enrich(adata, group="11", org="mmusculus",gprofiler_kwargs={"sources": ["GO:BP"]})  # or "hsapiens"
df = enr.copy()
df2 = df.query("term_size >= 10 and term_size <= 300").copy()
plot_enrichment_bar(df2)

sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")
enr = sc.queries.enrich(adata, group="19", org="mmusculus",gprofiler_kwargs={"sources": ["GO:BP"]})  # or "hsapiens"
df = enr.copy()
df2 = df.query("term_size >= 10 and term_size <= 300").copy()
plot_enrichment_bar(df2)

#######################################

genes = ['Hoxd13','Hoxa11os','Hoxd11',"leiden","Msx1"]
for gene in genes:
    scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color= gene, add_margin=0.15, alpha = 1,
                                     size = 100,cmap = "viridis", arrow_color ="orange", use_raw = True, title = gene)

sc.pl.embedding(adata, basis = "bc_UMAP", color = ["leiden"], use_raw=True, cmap = "viridis", palette = "vega_20_scanpy")

for gene in genes:
    sc.pl.embedding(adata, basis = "bc_UMAP", color = gene, use_raw=True, cmap = "viridis", palette = "vega_20_scanpy")

sc.pl.embedding(adata, basis = "bc_UMAP", color = gene, use_raw=True, cmap = "viridis")
sc.pl.embedding(adata, basis = "bc_UMAP", color = gene, use_raw=True, cmap = "viridis")

gene = "leiden"
scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color= gene, add_margin=0.15, alpha = 1,
                                 size = 100,cmap = "viridis", arrow_color ="black", use_raw = True, 
                                 title = gene, density = 2, palette = "vega_20_scanpy",frameon = True)

scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color= "Msx1", add_margin=0.15, alpha = 1,
                                 size = 100,cmap = "viridis", arrow_color ="orange", layer = "Ms",  
                                 title = "Msx1", density = 2, palette = "vega_20_scanpy",frameon = False)


scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color= "Shox2", add_margin=0.15, alpha = 1,
                                 size = 100,cmap = "viridis", arrow_color ="orange", layer = "Ms", 
                                 title = "Shox2", density = 2, palette = "vega_20_scanpy",frameon = False)

scv.pl.velocity_embedding_stream(adata, basis="bc_UMAP", color= "latent_time", add_margin=0.15, alpha = 1,
                                 size = 100,cmap = "viridis", arrow_color ="orange", layer = "Ms", 
                                 title = "latent_time", density = 2, palette = "vega_20_scanpy",frameon = False)



####################################################################################

### cell rank

vk = cr.kernels.VelocityKernel(adata)
vk.compute_transition_matrix()

ck = cr.kernels.ConnectivityKernel(adata)
ck.compute_transition_matrix()

combined_kernel = 0.8 * vk + 0.2 * ck

vk.plot_projection()


n_macrostates = 8
cluster_key = "leiden"
target_cluster = "11"

g = cr.estimators.GPCCA(vk)
g.compute_macrostates(n_states = 8, cluster_key='leiden')
g.plot_macrostates(which="all", legend_loc="right", s=100)

g.set_terminal_states(states=["11", "8", "5"], allow_overlap= True)
g.plot_macrostates(which="terminal", legend_loc="right", s=100)

g.predict_initial_states(allow_overlap=True)
g.plot_macrostates(which="initial", s=100)

g.compute_fate_probabilities()
g.plot_fate_probabilities(same_plot=False)

cr.pl.circular_projection(adata, keys=["leiden"], legend_loc="right")




import pandas as pd
import cellrank as cr

# per-cell fate probabilities for lineage "11"
fp = adata.obsm["lineages_fwd"]["11"]   # or whichever key stores your fate probs

fp_11 = np.asarray(fp).squeeze()   # shape: (n_cells,)

mean_order = (
    pd.DataFrame({
        "leiden": adata.obs["leiden"].astype(str).values,
        "fp_11": fp_11
    })
    .groupby("leiden")["fp_11"]
    .mean()
    .sort_values(ascending=False)
    .index
    .tolist()
)

cr.pl.aggregate_fate_probabilities(
    adata,
    mode="violin",
    lineages=["11"],
    cluster_key="leiden",
    order=mean_order,
)



sc.tl.paga(adata, groups="leiden")

cr.pl.aggregate_fate_probabilities( adata,mode="paga_pie",cluster_key="leiden",
    legend_kwargs={"loc": "upper right out"},fontsize=4,edge_width_scale=0.3,dpi=150,)

######################

fate_to_target = pd.Series(
    np.asarray(g.fate_probabilities["11"]).ravel(),
    index=adata.obs_names,
    name="fate_to_target"
)

adata.obs[f"fate_to_{target_cluster}"] = fate_to_target

# -------------------------
# 7) Rank clusters by mean fate probability to cluster 11
# -------------------------
cluster_ranking = (
    pd.concat(
        [adata.obs["leiden"], fate_to_target],
        axis=1
    )
    .groupby(cluster_key)["fate_to_target"]
    .agg(["mean", "median", "size"])
    .sort_values("mean", ascending=False)
)

print("\nCluster ranking by fate probability toward cluster 11:")
print(cluster_ranking)

# save ranking table if desired
cluster_ranking.to_csv(f"cluster_ranking_to_{target_cluster}.csv")

# barplot
plt.figure(figsize=(5, 3))
ax = sns.barplot(
    x=cluster_ranking.index.astype(str),
    y=cluster_ranking["mean"].values, color = "black",
)
ax.set_xlabel("Cluster")
ax.set_ylabel("Probability per cluster")
ax.set_title("Mean fate probability towards cluster 11")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.show()


ax = sns.barplot(
    x=cluster_ranking.index.astype(str)[cluster_ranking.index.astype(str) != "11"],
    y=cluster_ranking.loc[cluster_ranking.index.astype(str) != "11", "mean"].values,
    color="black",
)
ax.set_xlabel("Cluster")
ax.set_ylabel("Probability per cluster")
ax.set_title("Mean fate probability towards cluster 11")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.show()


##################################### work until here

scv.tl.velocity(adata, mode="dynamical")
scv.tl.velocity_graph(adata)


scv.tl.latent_time(adata, root_key= "root_cells_0.95")

adata.obs["root_cells_19"] = adata.obs["root_cells_0.95"].reindex(adata_full.obs_names).fillna(0).astype(int)


# mark leiden cluster 19 as root cells
adata.obs["root_19"] = (adata.obs["leiden"].astype(str) == "19").astype(float)

# recompute latent time using those roots
scv.tl.latent_time(adata, root_key="root_19")
scv.tl.velocity_pseudotime(adata, root_key="root_19" )
# plot
scv.pl.scatter(adata, color="latent_time", basis="bc_UMAP")
scv.pl.scatter(adata, color="velocity_pseudotime", basis="bc_UMAP")





distal_drivers = g.compute_lineage_drivers(
                        lineages="11",                 # target state / lineage
                        cluster_key="leiden",
                        clusters=["19"],   # restrict to the relevant transition path
                        use_raw=False,
                    )


model = cr.models.GAM(adata)

with warnings.catch_warnings():
    warnings.simplefilter("ignore")

    cr.pl.heatmap(
        adata,
        model=model,  # use the model from before
        lineages="11",
        cluster_key="leiden",
        show_fate_probabilities=True,
        data_key="X",
        genes=distal_drivers.head(50).index,
        time_key="velocity_pseudotime",
        figsize=(12, 10),
        show_all_genes=True,
    )   


import warnings

# keep only leiden 19 and 11
adata_sub = adata[adata.obs["leiden"].astype(str).isin(["19", "11"])].copy()

with warnings.catch_warnings():
    warnings.simplefilter("ignore")

    cr.pl.heatmap(
        adata_sub,
        model=model,
        lineages="11",
        cluster_key="leiden",
        show_fate_probabilities=True,
        data_key="X",
        genes=distal_drivers.head(50).index,
        time_key="velocity_pseudotime",
        figsize=(12, 10),
        show_all_genes=True,
    )
    
######## GO of the distal_drivers


# keep only valid drivers, ranked by correlation with lineage 11
drivers_for_go = (
    distal_drivers
    .dropna(subset=["11_corr", "11_pval", "11_qval"])
    .sort_values("11_corr", ascending=False)
)

# choose how many genes to test
genes = drivers_for_go.head(100).index.tolist()

# GO:BP enrichment with g:Profiler through Scanpy
enr = sc.queries.enrich(
    genes,
    org="mmusculus",
    gprofiler_kwargs={"sources": ["GO:BP"]}
)

# basic filtering for plotting
df = enr.copy()
df2 = df.query("term_size >= 10 and term_size <= 300").copy()

plot_enrichment_bar(df2, color = "darkcyan")  
