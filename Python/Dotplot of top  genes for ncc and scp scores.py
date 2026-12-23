# -*- coding: utf-8 -*-
"""
Created on Wed Jun 17 19:01:45 2026

@author: Djouad
"""

import scanpy as sc
import matplotlib.pyplot as plt


# ============================================================
# 1. DEFINE THE TWO GENE LISTS
# ============================================================

ncc_genes = [
    "Lin28a",
    "Igdcc3",
    "Igf2bp1",
    "Ncl",
    "Fndc3c1",
    "Plcg2",
    "Grrp1",
    "Prtg",
    "Tfap2b",
    "Ldha",
    "Ipo5",
    "Crabp1",
    "Hspd1",
    "Lin28b",
    "Crabp2",
    "Sept11",
    "Pkm",
    "Pax3",
    "Fkbp4",
    "Trim71",
    "Bcat1",
    "Psat1",
    "Nap1l1",
    "Mybbp1a",
]

scp_genes = [
    "Gpm6b",
    "S100a16",
    "Tmem176b",
    "Aes",
    "Ckb",
    "Lgals1",
    "Sparc",
    "Serpine2",
    "Anxa6",
    "Anxa5",
    "Mfap2",
    "Itm2b",
    "Malat1",
    "Cst3",
    "Prnp",
    "Celf2",
    "Ctsb",
    "Kif21a",
    "Tuba1a",
    "Syt11",
    "Zfp536",
    "Clic1",
    "Uchl1",
    "Csrp1",
    "Nell2",
]


# ============================================================
# 2. CHECK WHICH GENES EXIST IN THE ANNDATA
# ============================================================

ncc_present = [
    gene for gene in ncc_genes
    if gene in cut_all.var_names
]

scp_present = [
    gene for gene in scp_genes
    if gene in cut_all.var_names
]

ncc_missing = [
    gene for gene in ncc_genes
    if gene not in cut_all.var_names
]

scp_missing = [
    gene for gene in scp_genes
    if gene not in cut_all.var_names
]

print("Missing NCC genes:", ncc_missing)
print("Missing SCP genes:", scp_missing)


# Dictionary labels become annotations on the dotplot
gene_groups = {
    "NCC": ncc_present,
    "SCP": scp_present,
}


# ============================================================
# 3. MAKE THE DOTPLOT
# ============================================================


sc.pl.dotplot(
    cut_all,
    var_names=gene_groups,

    # Change to "leiden", "group", "stade", etc. when needed
    groupby="sample",

    # Use your log-normalized expression layer
    #layer="none",
    use_raw=True,

    # Scale each gene across the displayed groups
    standard_scale="var",

    # Places genes on rows, which is easier for a long gene list
    swap_axes=False,

    # Edit the plot size here
    figsize=(14,3.5),

    # Dot appearance
    dot_min=0,
    dot_max=1,
    smallest_dot=10,

    # Color map
    cmap="Reds",

    # Do not cluster the samples
    dendrogram=True,
    show=True,
)