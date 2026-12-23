# -*- coding: utf-8 -*-
"""
Created on Tue Mar 17 12:17:50 2026

@author: Djouad
"""

import pandas as pd
import scanpy as sc

marker_file = r"Z:/Jholy/IR/other/my python objects/adameyko_markers.xlsx"

# read the sheet with marker columns
markers_df = pd.read_excel(marker_file, sheet_name="top_markers_by_column")

markers_df.head()

marker_dict = {
    col: markers_df[col].dropna().astype(str).tolist()
    for col in markers_df.columns
}

# inspect
for k, v in marker_dict.items():
    print(k, len(v), v[:5])
    
    
adata2 = adata.copy()   # or whatever your object is called

for identity, genes in marker_dict.items():
    # keep only genes present in adata2
    genes_use = [g for g in genes if g in adata2.var_names]

    print(f"{identity}: {len(genes_use)}/{len(genes)} genes found")

    if len(genes_use) == 0:
        print(f"Skipping {identity}, no genes found")
        continue

    sc.tl.score_genes(
        adata2,
        gene_list=genes_use,
        score_name=f"{identity}_score",
        use_raw=False
    )
    
    
adata= adata2.copy()

sc.set_figure_params(figsize=(8, 5), frameon=False)
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'leiden',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

sc.pl.embedding(adata, basis = "bc_UMAP", color = 'NCC_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Hmga2',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Hub_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Serpine2',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Top2a',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")


sc.pl.embedding(adata, basis = "bc_UMAP", color = 'SC_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Mpz',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")


sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Melanocytes_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Dct',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")



sc.pl.embedding(adata, basis = "bc_UMAP", color = 'SatGlia_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Fabp7',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")


sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Symp_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Sensory_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

sc.pl.embedding(adata, basis = "bc_UMAP", color = 'enFib_score',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Col1a1',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Prrx1',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")




sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Top2a',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")

sc.pl.embedding(adata, basis = "bc_UMAP", color = 'leiden',  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")


sc.tl.leiden(adata, resolution = 1)

adata.obs["leiden"] = adata.obs["leiden"].astype(str)

# cluster-to-label mapping
cluster_map = {
    "0": "Schwann cells",
    "1": "NCC",
    "2": "SCP_proliferative",
    "3": "SCP",
    "4": "endFibroblast",
    "5": "Melanoblast",
    "6": "Glia",
    }

# create new column
adata.obs["subpopulations"] = adata.obs["leiden"].map(cluster_map)

# check result
adata.obs[["leiden", "subpopulations"]].head()

sc.pl.embedding(adata, basis = "bc_UMAP", color = "subpopulations",  size = 300, show=False).set(xlabel="UMAP1", ylabel="UMAP2")

















   
dim_vars = ['NCC_score','Hmga2','Hub_score','Serpine2','enFib_score','Col1a1','SatGlia_score',
            'Fabp7','Melanocytes_score','Dct','SC_score','Mpz','Top2a']   
for gene in dim_vars:
    sc.pl.embedding(adata, basis = "bc_UMAP", color = gene,  size = 300, show = False, cmap = "viridis", layer = "spliced_norm_log1p").set(xlabel="UMAP1", ylabel="UMAP2")
    fig = plt.gcf()
    ax = fig.axes[0]
    cbar_ax = fig.axes[-1]

    ax.set_xlabel("UMAP1", fontsize=18)
    ax.set_ylabel("UMAP2", fontsize=18)
    ax.set_title(gene, fontsize=22)

    ax.set_xticks([])
    ax.set_yticks([])

    # Remove colorbar numeric ticks
    cbar_ax.set_yticks([])
    cbar_ax.set_ylabel("")

    # Add Max above and Min below the colorbar
    cbar_ax.text(
        0.5, 1.02, "Max",
        transform=cbar_ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=12,
        fontweight="bold",
    )

    cbar_ax.text(
        0.5, -0.02, "Min",
        transform=cbar_ax.transAxes,
        ha="center",
        va="top",
        fontsize=12,
        fontweight="bold",
    )

    plt.tight_layout()
    plt.show()






