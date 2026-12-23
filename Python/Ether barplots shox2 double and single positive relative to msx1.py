# -*- coding: utf-8 -*-
"""
Created on Tue Jun  2 17:27:21 2026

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

adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e10.5_pp_scv_model_annotated.h5ad")
adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e10.5_pp_scv_3hpa_annotated_model.h5ad")
adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e12.5_pp_plot_adata.h5ad")

adata

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.sparse import issparse


def get_gene_expression(
    adata,
    gene,
    layer=None,
    use_raw=False
):
    if use_raw:
        if adata.raw is None:
            raise ValueError("adata.raw is None.")
        if gene not in adata.raw.var_names:
            raise ValueError(f"{gene} not found in adata.raw.var_names.")
        expr = adata.raw[:, gene].X

    elif layer is not None:
        if gene not in adata.var_names:
            raise ValueError(f"{gene} not found in adata.var_names.")
        if layer not in adata.layers:
            raise ValueError(f"{layer} not found in adata.layers.")
        expr = adata[:, gene].layers[layer]

    else:
        if gene not in adata.var_names:
            raise ValueError(f"{gene} not found in adata.var_names.")
        expr = adata[:, gene].X

    if issparse(expr):
        expr = expr.toarray().ravel()
    else:
        expr = np.asarray(expr).ravel()

    return expr


def stacked_gene1_positive_composition(
    adata,
    gene1,
    gene2,
    group_key="group",
    layer=None,
    use_raw=False,
    threshold1=0,
    threshold2=0,
    group_order=None,

    figsize=(7, 5),
    double_positive_color="darkred",
    single_positive_color="lightcoral",

    title=None,
    title_fontsize=14,
    label_fontsize=12,
    tick_fontsize=10,
    legend_fontsize=10,
    rotation=45,

    show_legend=True,
    ylim=(0, 100),
):
    """
    Makes a stacked barplot showing, within gene1-positive cells:

        bottom: gene1+ gene2+  = double positive
        top:    gene1+ gene2-  = single positive for gene1 only

    Percentages are relative to total gene1-positive cells in each group.
    Therefore, each bar adds up to 100%.
    """

    # -----------------------------
    # Get expression
    # -----------------------------
    expr1 = get_gene_expression(
        adata,
        gene1,
        layer=layer,
        use_raw=use_raw
    )

    expr2 = get_gene_expression(
        adata,
        gene2,
        layer=layer,
        use_raw=use_raw
    )

    # -----------------------------
    # Define populations
    # -----------------------------
    gene1_positive = expr1 > threshold1
    gene2_positive = expr2 > threshold2
    gene2_negative = expr2 <= threshold2

    double_positive = gene1_positive & gene2_positive
    single_positive = gene1_positive & gene2_negative

    # -----------------------------
    # Build dataframe
    # -----------------------------
    df = pd.DataFrame({
        "group": adata.obs[group_key].astype(str).values,
        gene1: expr1,
        gene2: expr2,
        f"{gene1}_positive": gene1_positive,
        f"{gene2}_positive": gene2_positive,
        f"{gene1}+_{gene2}+": double_positive,
        f"{gene1}+_{gene2}-": single_positive,
    })

    # -----------------------------
    # Summarize per group
    # -----------------------------
    summary = (
        df.groupby("group", observed=True)
        .agg(
            total_cells=("group", "size"),
            gene1_positive_cells=(f"{gene1}_positive", "sum"),
            double_positive_cells=(f"{gene1}+_{gene2}+", "sum"),
            single_positive_cells=(f"{gene1}+_{gene2}-", "sum"),
        )
        .reset_index()
    )

    summary["percent_double_positive"] = np.where(
        summary["gene1_positive_cells"] > 0,
        summary["double_positive_cells"] / summary["gene1_positive_cells"] * 100,
        np.nan
    )

    summary["percent_single_positive"] = np.where(
        summary["gene1_positive_cells"] > 0,
        summary["single_positive_cells"] / summary["gene1_positive_cells"] * 100,
        np.nan
    )

    # -----------------------------
    # Apply group order
    # -----------------------------
    if group_order is not None:
        summary["group"] = pd.Categorical(
            summary["group"],
            categories=group_order,
            ordered=True
        )
        summary = summary.sort_values("group")
    else:
        summary = summary.sort_values("group")

    print(summary)

    # -----------------------------
    # Plot
    # -----------------------------
    x = np.arange(summary.shape[0])
    groups = summary["group"].astype(str).values

    double_vals = summary["percent_double_positive"].values
    single_vals = summary["percent_single_positive"].values

    fig, ax = plt.subplots(figsize=figsize)

    # Double positive at the bottom
    ax.bar(
        x,
        double_vals,
        color=double_positive_color,
        label=f"{gene1}+ {gene2}+"
    )

    # Single positive on top
    ax.bar(
        x,
        single_vals,
        bottom=double_vals,
        color=single_positive_color,
        label=f"{gene1}+ {gene2}-"
    )

    ax.set_xticks(x)
    ax.set_xticklabels(groups, rotation=rotation, ha="right")

    ax.set_ylabel(
        f"% of {gene1}+ cells",
        fontsize=label_fontsize
    )

    ax.set_xlabel(
        group_key,
        fontsize=label_fontsize
    )

    if title is None:
        title = f"Composition of {gene1}+ cells over time"

    ax.set_title(title, fontsize=title_fontsize)

    ax.tick_params(axis="both", labelsize=tick_fontsize)

    if ylim is not None:
        ax.set_ylim(ylim)

    if show_legend:
        ax.legend(
            frameon=False,
            fontsize=legend_fontsize,
            bbox_to_anchor=(1.05, 1),
            loc="upper left"
        )

    plt.tight_layout()
    plt.show()

    return summary, df


summary_stack, cell_df_stack = stacked_gene1_positive_composition(
    cut_ncc_e125,
    gene1="Sox10",
    gene2="Serpine2",
    group_key="group",
    use_raw=False,
    layer=None,
    threshold1=0,
    threshold2=0,
    group_order=["uncut","3hpa"],

    figsize=(5,3),

    double_positive_color="tomato",
    single_positive_color="lightblue",

    title="Shox2+ cell composition over time",
    title_fontsize=14,
    label_fontsize=14,
    tick_fontsize=14,
    legend_fontsize=14,
)


summary_stack, cell_df_stack = stacked_gene1_positive_composition(
    cut_ncc,
    gene1="Cdh6",
    gene2="Itga4",
    group_key="group",
    use_raw=True,
    layer=None,
    threshold1=0,
    threshold2=0.5,
    group_order=["uncut","3hpa"],

    figsize=(5,3),

    double_positive_color="tomato",
    single_positive_color="lightblue",

    title="Shox2+ cell composition over time",
    title_fontsize=14,
    label_fontsize=14,
    tick_fontsize=14,
    legend_fontsize=14,
)