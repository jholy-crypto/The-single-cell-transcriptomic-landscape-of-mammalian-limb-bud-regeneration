# -*- coding: utf-8 -*-
"""
Created on Tue Jun  2 13:52:29 2026

@author: Djouad
"""
stream_vars = ["Msx1","Top2a","Fos","Egr1","Shox2","Hoxd13","Hoxd12","Hoxd11","Meis1"]
stream_vars = ["Top2a","Aurkb","Shox2","Msx1","Hoxd13"]
for gene in stream_vars:
    scv.pl.velocity_embedding_stream(
        adata,
        basis="bc_UMAP",
        color=gene,
        add_margin=0.15,
        alpha=1,
        size=200,
        cmap="viridis",
        arrow_color="orange",
        layer = "Ms",
        title=gene,
        show=False,
        
    )

    fig = plt.gcf()
    ax = fig.axes[0]
    cbar_ax = fig.axes[-1]

    # Increase title fontsize
    ax.set_title(gene, fontsize=18)

    # Remove numeric values from color scale
    cbar_ax.set_yticks([])
    cbar_ax.set_ylabel("")

    # Add Max above and Min below the color scale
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

    plt.show()
    
    
   

for gene in dim_vars:
    sc.pl.embedding(adata, basis = "bc_UMAP", color = gene,  size = 100, show = False, cmap = "inferno", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")

import scanpy as sc
import matplotlib.pyplot as plt

for gene in dim_vars:
    sc.pl.embedding(adata,basis="bc_UMAP",color=gene,size=100,show=False,cmap="viridis",layer=layer,)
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
    
    
dim_vars = ['Msx1','Pmaip1','Dkk2',"Tfap2c","Lhx9","Mef2c","Dusp5"]   
for gene in dim_vars:
    sc.pl.embedding(adata,basis="bc_UMAP",color=gene,size=100,show=False,cmap="inferno", layer = layer)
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