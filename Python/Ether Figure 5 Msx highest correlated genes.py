# -*- coding: utf-8 -*-
"""
Created on Mon May 18 19:10:36 2026

@author: Djouad
"""


sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Pmaip1',  size = 100, show = False, cmap = "inferno", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Msx1',  size = 100, show = False, cmap = "inferno", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Zic2',  size = 100, show = False, cmap = "inferno", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Lhx2',  size = 100, show = False, cmap = "inferno", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Tfap2c',  size = 100, show = False, cmap = "inferno", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")
sc.pl.embedding(adata, basis = "bc_UMAP", color = 'Lhx9',  size = 100, show = False, cmap = "inferno", layer = layer).set(xlabel="UMAP1", ylabel="UMAP2")
