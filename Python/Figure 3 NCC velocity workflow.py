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

##################################### IMPORT
adata = sc.read_loom("Z:/Jholy/my python objects/RNA velocity/cell specific objects/all_ncc.loom")
##################################### PREPROCESSING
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
scv.pp.filter_genes(adata, min_shared_counts=15) #uses both spliced and unspliced
scv.pp.normalize_per_cell(adata)#normalizes both spliced and unspliced
adata.raw = adata.copy()   # stores normalized gene expression (X and var) for later plotting
scv.pp.filter_genes_dispersion(adata, n_top_genes=5000, subset= False) #select HVG 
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
########################################### SCORING

df = pd.read_excel(r"Z:/Jholy/my python objects/Supplementary_figure_genesets_to_score.xlsx")
col = "NCC_top50"

genes = (df[col].dropna().astype(str).str.strip())
genes = genes[genes != ""]     # remove empty strings
genes = genes.unique().tolist()

genes_in_adata = [g for g in genes if g in adata.var_names]
print(f"{len(genes_in_adata)} / {len(genes)} genes found in adata")
sc.tl.score_genes(adata,gene_list=genes_in_adata,score_name="NCC_score", use_raw=False)

col = "Hub_top50"

genes = (df[col].dropna().astype(str).str.strip())
genes = genes[genes != ""]     # remove empty strings
genes = genes.unique().tolist()

genes_in_adata = [g for g in genes if g in adata.var_names]
print(f"{len(genes_in_adata)} / {len(genes)} genes found in adata")
sc.tl.score_genes(adata,gene_list=genes_in_adata,score_name="SCP_score", use_raw=False)

sc.pl.umap(adata, color="NCC_score", cmap = "viridis")
sc.pl.umap(adata, color="SCP_score", cmap = "viridis")
sc.pl.umap(adata, color="stade", cmap = "viridis")

sc.set_figure_params(figsize=(4, 5), frameon=False)
plt.rcParams["axes.titlesize"] = 25
plt.rcParams["axes.labelsize"] = 25
plt.rcParams["xtick.labelsize"] = 20
plt.rcParams["ytick.labelsize"] = 20 
plt.rcParams["axes.grid"] = False
plt.rcParams["figure.facecolor"] = "white"
plt.rcParams["axes.facecolor"] = "white"

sc.pl.violin(adata, groupby= "stade", keys = "NCC_score", size = 0, palette= ["#FFB000", "#FF0000"])
sc.pl.violin(adata, groupby= "stade", keys = "SCP_score", size = 0, palette=["#FFB000", "#FF0000"])

scv.pp.filter_genes_dispersion(adata, n_top_genes=5000, subset= True) #select HVG 

#################################### DYNAMICS RETRIEVAL
#recover dynamics
scv.tl.recover_dynamics(adata)#On HVG since subsetting was performed
#store dynamics
#adata.write_h5ad(r"Z:/Jholy/my python objects/adata_ncc_pp_scv_model_5000hvg.h5ad")
adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_ncc_pp_scv_model_5000hvg.h5ad")


q = adata.obs["NCC_score"].quantile(0.99)
root_mask = adata.obs["NCC_score"] >= q
root_cells = adata.obs_names[root_mask]
adata.obs["Root_99"] = root_mask

sc.pl.umap(adata, color=["NCC_score", "Root_99"])

#continue velocity computation with adata
scv.tl.velocity(adata, mode="dynamical")
scv.tl.velocity_graph(adata)
scv.tl.latent_time(adata, root_key="Root_99")

################################################### Batch correction
###integration / batch correction
import bbknn
bbknn.bbknn(adata, batch_key= "batch", n_pcs= 50, neighbors_within_batch=3)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution = 1)
sc.tl.rank_genes_groups(adata, groupby= "leiden")
adata.obsm["bc_UMAP"] = adata.obsm["X_umap"].copy()

################################################# plotting
scv.set_figure_params()

scv.pl.velocity_embedding_stream(adata, basis = 'umap', color = ['stade'], cmap = "viridis", 
                                 size = 1200, alpha = 0.5, sort_order = True, add_margin = 0.1, smooth = 1,
                                 max_length=2, palette = ["gold","red"])

scv.pl.velocity_embedding_stream(adata, basis = 'umap', color = ['latent_time'], cmap = "viridis", 
                                 size = 1200, alpha = 0.8, sort_order = True, add_margin = 0.1, smooth = 1,
                                 max_length=2, palette = ["gold","red"])

scv.pl.velocity_embedding_stream(adata, basis = 'bc_UMAP', color = ['SCP_score'], cmap = "viridis", 
                                 size = 500, alpha = 1, sort_order = True, add_margin = 0.2)

##############################

#sc.set_figure_params(figsize=(7, 5), frameon=False)
plt.rcParams["figure.titlesize"] = 50
plt.rcParams["axes.titlesize"] = 20
plt.rcParams["axes.labelsize"] = 18
plt.rcParams["xtick.labelsize"] = 16
plt.rcParams["ytick.labelsize"] = 16 
plt.rcParams["axes.grid"] = False

sc.pl.embedding(adata, color = ['SCP_score'], basis = "bc_UMAP", cmap = "viridis")
sc.pl.embedding(adata, color = ['NCC_score'], basis = "bc_UMAP", cmap = "viridis")
sc.pl.embedding(adata, color = ['stade'], basis = "bc_UMAP")

fig, ax = plt.subplots(figsize=(6, 6))
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'SCP_score',  size = 200, show = False, cmap = "viridis", layer = "Ms").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'NCC_score',  size = 200, show = False, cmap = "viridis", layer = "Ms").set(xlabel="UMAP1", ylabel="UMAP2", ax = ax)

sc.set_figure_params(figsize=(4, 5), frameon=False)
plt.rcParams["axes.titlesize"] = 25
plt.rcParams["axes.labelsize"] = 25
plt.rcParams["xtick.labelsize"] = 20
plt.rcParams["ytick.labelsize"] = 20 
plt.rcParams["axes.grid"] = False

sc.pl.violin(adata, groupby= "stade", keys = "NCC_score", size = 0, palette= ["gold","red"])
sc.pl.violin(adata, groupby= "stade", keys = "SCP_score", size = 0, palette= ["gold","red"])

##############################
#plot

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


adata = sc.read_loom("Z:/Jholy/my python objects/RNA velocity/cell specific objects/all_ncc.loom")
##################################### PREPROCESSING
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
scv.pp.filter_genes_dispersion(adata, n_top_genes=5000, subset= False) #select HVG 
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

#############################################################

cut_ncc = adata[adata.obs["sample"].isin(["E10.5 uncut","E10.5 3hpa"])].copy()

#params
#list of genes
genes = ['Htra2','Hspa4l','Ppp4r1',"Eed",'Asxl1','Prdm2','Heyl','Hes6','Cdc73','Top2a','Knl1','Kif23',
         'Sc5d','Zadh2','Bpnt1','Anxa2','Akap12','Phldb2']

#reorder groups

order = ["E10.5 uncut", "E10.5 3hpa"]
cut_ncc.obs["sample"] = cut_ncc.obs["sample"].astype("category")
cut_ncc.obs["sample"] = cut_ncc.obs["sample"].cat.reorder_categories(order, ordered=True)


for gene in genes :
    try: 
        sc.pl.violin(cut_ncc, keys = gene,groupby= "sample", palette= ["pink","red"])
    except Exception as e:
        print(f"failed on {gene}: {e}")


sc.tl.rank_genes_groups(cut_ncc, groupby="sample", groups=["E10.5 3hpa"], reference="E10.5 uncut", method="wilcoxon")
sample_markers = sc.get.rank_genes_groups_df(cut_ncc, group = "E10.5 3hpa")
sample_markers_s = sample_markers[(sample_markers["pvals"] < 0.05)].copy()


sample_markers_d = sample_markers[(sample_markers["pvals"] < 0.05) &(sample_markers["logfoldchanges"] < 0)].copy()

sample_markers.to_excel(r"z:/Jholy/my python objects/E10.5 DEG relative to E10.5 uncut.xlsx")

genes = sample_markers_s["names"].dropna().tolist()
enr = sc.queries.enrich(
    genes,
    org="mmusculus",
    gprofiler_kwargs={"sources": ["GO:BP"]}
)
# basic filtering for plotting
df = enr.copy()
df2 = df.query("term_size >= 10 and term_size <= 300").copy()
plot_enrichment_bar(df2, color = "gray")  


genes = sample_markers_d["names"].dropna().tolist()
enr = sc.queries.enrich(
    genes,
    org="mmusculus",
    gprofiler_kwargs={"sources": ["GO:BP"]}
)
# basic filtering for plotting
df = enr.copy()
df2 = df.query("term_size >= 10 and term_size <= 300").copy()
plot_enrichment_bar(df2, color = "tomato") 




