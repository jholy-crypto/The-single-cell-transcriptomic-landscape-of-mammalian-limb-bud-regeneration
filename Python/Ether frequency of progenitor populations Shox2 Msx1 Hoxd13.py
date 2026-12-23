# -*- coding: utf-8 -*-
"""
Created on Thu Apr 16 15:04:03 2026

@author: Djouad
"""

#!/usr/bin/env python3

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# ============================================================
# USER SETTINGS
# ============================================================

# Metadata column in adata.obs
group_col = "group"

# Genes to classify
genes = ["Msx1", "Shox2", "Hoxd13"]

# Expression threshold: expression > positive_threshold = positive
positive_threshold = 0

# Save outputs
save_tables = True
save_plots = True

# Frequencies relative to:
# "all_cells"  -> all cells in each group
# "focal_only" -> only focal-positive cells in each group
normalization_mode = "focal_only"

# Which focal-positive compartments to analyze
focal_markers = ["Msx1", "Shox2","Hoxd13"]

# Set your preferred group order here
# Example:
# group_order = ["E10.5", "E11.5", "E12.5", "E13.5"]
group_order = None

# ------------------------------------------------------------
# PLOT SETTINGS
# ------------------------------------------------------------

# Stacked barplot palette
stacked_palette_name = "Set1"

# Normal barplot palette
normal_palette_name = "Reds"

# If True, avoids the very palest shades in Reds
skip_lightest_red = True

# Figure export resolution
plot_dpi = 400

# Font sizes
base_fontsize = 16
title_fontsize = 20
label_fontsize = 18
tick_fontsize = 15
legend_fontsize = 14
legend_title_fontsize = 15
facet_title_fontsize = 16

# Figure sizes
stacked_figsize = (13, 8)
facet_height = 5.2
facet_aspect = 1.35


# ============================================================
# GLOBAL FONT SETTINGS
# ============================================================
plt.rcParams.update({
    "font.size": base_fontsize,
    "axes.titlesize": title_fontsize,
    "axes.labelsize": label_fontsize,
    "xtick.labelsize": tick_fontsize,
    "ytick.labelsize": tick_fontsize,
    "legend.fontsize": legend_fontsize,
    "legend.title_fontsize": legend_title_fontsize,
    "figure.titlesize": title_fontsize,
})
sns.set_context("talk")


# ============================================================
# HELPER FUNCTIONS
# ============================================================
def get_palette(n, palette_name="Set1", skip_lightest=False):
    """
    Return a palette with n colors.
    Optionally skip the lightest color for sequential palettes like Reds.
    """
    if skip_lightest:
        colors = sns.color_palette(palette_name, n_colors=n + 1)[1:]
    else:
        colors = sns.color_palette(palette_name, n_colors=n)
    return colors


def make_identity_strings(binary_df, genes):
    sign_df = binary_df.replace({1: "+", 0: "-"})
    identity = (
        genes[0] + sign_df[genes[0]] + " " +
        genes[1] + sign_df[genes[1]] + " " +
        genes[2] + sign_df[genes[2]]
    )
    return identity


def get_focal_identity_order(focal_gene):
    if focal_gene == "Msx1":
        return [
            "Msx1+ Shox2+ Hoxd13+",
            "Msx1+ Shox2+ Hoxd13-",
            "Msx1+ Shox2- Hoxd13+",
            "Msx1+ Shox2- Hoxd13-",
        ]
    elif focal_gene == "Shox2":
        return [
            "Msx1+ Shox2+ Hoxd13+",
            "Msx1+ Shox2+ Hoxd13-",
            "Msx1- Shox2+ Hoxd13+",
            "Msx1- Shox2+ Hoxd13-",
        ]
    elif focal_gene == "Hoxd13":
        return [
            "Msx1+ Shox2+ Hoxd13+",
            "Msx1- Shox2+ Hoxd13+",
            "Msx1+ Shox2- Hoxd13+",
            "Msx1- Shox2- Hoxd13+",
        ]
    else:
        raise ValueError(f"Unsupported focal_gene: {focal_gene}")


def get_focal_identity_labels(focal_gene):
    if focal_gene == "Msx1":
        return {
            "Msx1+ Shox2+ Hoxd13+": "Msx1+ Shox2+ Hoxd13+",
            "Msx1+ Shox2+ Hoxd13-": "Msx1+ Shox2+ Hoxd13-\n(naive proximal transition)",
            "Msx1+ Shox2- Hoxd13+": "Msx1+ Shox2- Hoxd13+\n(naive distal transition)",
            "Msx1+ Shox2- Hoxd13-": "Msx1+ Shox2- Hoxd13-\n(naive)",
        }
    elif focal_gene == "Shox2":
        return {
            "Msx1+ Shox2+ Hoxd13+": "Msx1+ Shox2+ Hoxd13+",
            "Msx1+ Shox2+ Hoxd13-": "Msx1+ Shox2+ Hoxd13-\n(naive proximal transition)",
            "Msx1- Shox2+ Hoxd13+": "Msx1- Shox2+ Hoxd13+",
            "Msx1- Shox2+ Hoxd13-": "Msx1- Shox2+ Hoxd13-\n(proximal differentiating cell)",
        }
    elif focal_gene == "Hoxd13":
        return {
            "Msx1+ Shox2+ Hoxd13+": "Msx1+ Shox2+ Hoxd13+",
            "Msx1- Shox2+ Hoxd13+": "Msx1- Shox2+ Hoxd13+",
            "Msx1+ Shox2- Hoxd13+": "Msx1+ Shox2- Hoxd13+\n(naive distal transition)",
            "Msx1- Shox2- Hoxd13+": "Msx1- Shox2- Hoxd13+\n(distal differentiating cell)",
        }
    else:
        raise ValueError(f"Unsupported focal_gene: {focal_gene}")


# ============================================================
# MAIN FUNCTION
# ============================================================
def compute_focal_positive_panels(
    adata,
    focal_gene,
    group_col="group",
    genes=("Msx1", "Shox2", "Hoxd13"),
    positive_threshold=0,
    group_order=None,
    normalization_mode="focal_only",
    save_tables=True,
    save_plots=True,
    output_prefix=None,
    stacked_palette_name="Set1",
    normal_palette_name="Reds",
    skip_lightest_red=True,
    plot_dpi=400,
    stacked_figsize=(13, 8),
    facet_height=5.2,
    facet_aspect=1.35,
    title_fontsize=20,
    label_fontsize=18,
    tick_fontsize=15,
    legend_fontsize=14,
    legend_title_fontsize=15,
    facet_title_fontsize=16,
):
    genes = list(genes)

    if group_col not in adata.obs.columns:
        raise ValueError(f"Column '{group_col}' not found in adata.obs")

    missing_genes = [g for g in genes if g not in adata.var_names]
    if missing_genes:
        raise ValueError(f"Missing genes in adata.var_names: {missing_genes}")

    if focal_gene not in genes:
        raise ValueError(f"focal_gene '{focal_gene}' must be one of {genes}")

    if normalization_mode not in ["all_cells", "focal_only"]:
        raise ValueError("normalization_mode must be 'all_cells' or 'focal_only'")

    if output_prefix is None:
        output_prefix = f"{focal_gene}_positive_panel"

    identity_order = get_focal_identity_order(focal_gene)
    identity_labels = get_focal_identity_labels(focal_gene)

    stacked_palette = get_palette(
        n=len(identity_order),
        palette_name=stacked_palette_name,
        skip_lightest=False
    )

    normal_palette = get_palette(
        n=len(identity_order),
        palette_name=normal_palette_name,
        skip_lightest=skip_lightest_red
    )

    # ------------------------------------------------
    # Extract expression matrix
    # ------------------------------------------------
    X = adata[:, genes].X
    if hasattr(X, "toarray"):
        X = X.toarray()

    expr = pd.DataFrame(X, columns=genes, index=adata.obs_names)

    # ------------------------------------------------
    # Binarize expression
    # ------------------------------------------------
    binary = (expr > positive_threshold).astype(int)

    # ------------------------------------------------
    # Build identities
    # ------------------------------------------------
    full_identity = make_identity_strings(binary, genes)
    adata.obs["identity_3genes"] = full_identity.values

    # ------------------------------------------------
    # Working dataframe
    # ------------------------------------------------
    df_all = adata.obs[[group_col]].copy()
    df_all["identity_3genes"] = full_identity.values
    df_all[f"{focal_gene}_positive"] = (binary[focal_gene] == 1).values

    if group_order is not None:
        df_all[group_col] = pd.Categorical(
            df_all[group_col],
            categories=group_order,
            ordered=True
        )

    # ------------------------------------------------
    # Keep focal-positive cells only
    # ------------------------------------------------
    df_focal = df_all[df_all[f"{focal_gene}_positive"]].copy()

    df_focal["identity_3genes"] = pd.Categorical(
        df_focal["identity_3genes"],
        categories=identity_order,
        ordered=True
    )

    # ------------------------------------------------
    # Counts
    # ------------------------------------------------
    count_table = pd.crosstab(
        df_focal[group_col],
        df_focal["identity_3genes"],
        dropna=False
    )

    count_table = count_table.reindex(columns=identity_order, fill_value=0)

    if group_order is not None:
        count_table = count_table.reindex(group_order, fill_value=0)

    # ------------------------------------------------
    # Denominator
    # ------------------------------------------------
    if normalization_mode == "all_cells":
        denominator = df_all.groupby(group_col).size()
        ylab = "Percentage of all cells"
        title = f"{focal_gene}+ subclass frequencies by group (relative to all cells)"
    else:
        denominator = df_focal.groupby(group_col).size()
        ylab = f"Percentage of {focal_gene}+ cells"
        title = f"{focal_gene}+ subclass frequencies by group (relative to {focal_gene}+ cells)"

    denominator = denominator.reindex(count_table.index, fill_value=0)
    freq_table = count_table.div(denominator.replace(0, np.nan), axis=0) * 100
    freq_table = freq_table.fillna(0)

    # ------------------------------------------------
    # Save tables
    # ------------------------------------------------
    if save_tables:
        count_table.to_csv(f"{output_prefix}_counts_by_group.csv")
        freq_table.to_csv(f"{output_prefix}_frequencies_by_group.csv")
        df_focal.to_csv(f"{output_prefix}_cell_identities.csv")

    # =================================================
    # STACKED BARPLOT -> Set1
    # =================================================
    fig, ax = plt.subplots(figsize=stacked_figsize)

    freq_table.plot(
        kind="bar",
        stacked=True,
        width=0.85,
        ax=ax,
        color=stacked_palette
    )

    ax.set_xlabel(group_col, fontsize=label_fontsize)
    ax.set_ylabel(ylab, fontsize=label_fontsize)
    ax.set_title(title, fontsize=title_fontsize)
    ax.tick_params(axis="x", labelsize=tick_fontsize, rotation=45)
    ax.tick_params(axis="y", labelsize=tick_fontsize)

    for label in ax.get_xticklabels():
        label.set_horizontalalignment("right")

    ax.legend(
        title="Identity",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        frameon=False,
        fontsize=legend_fontsize,
        title_fontsize=legend_title_fontsize
    )

    plt.tight_layout()

    if save_plots:
        plt.savefig(f"{output_prefix}_stacked_barplot.png", dpi=plot_dpi, bbox_inches="tight")
        plt.savefig(f"{output_prefix}_stacked_barplot.pdf", bbox_inches="tight")

    plt.show()

    # =================================================
    # REGULAR BARPLOTS -> Reds
    # =================================================
    freq_long = (
        freq_table.reset_index()
        .melt(id_vars=group_col, var_name="identity", value_name="frequency")
    )

    count_long = (
        count_table.reset_index()
        .melt(id_vars=group_col, var_name="identity", value_name="count")
    )

    plot_df = freq_long.merge(count_long, on=[group_col, "identity"], how="left")
    plot_df["identity_label"] = plot_df["identity"].map(identity_labels)

    g = sns.catplot(
        data=plot_df,
        x=group_col,
        y="frequency",
        col="identity_label",
        col_wrap=2,
        kind="bar",
        order=group_order,
        col_order=[identity_labels[i] for i in identity_order],
        sharey=False,
        height=facet_height,
        aspect=facet_aspect,
        palette=normal_palette
    )

    g.set_axis_labels(group_col, ylab)
    g.set_titles("{col_name}", size=facet_title_fontsize)

    for ax in g.axes.flatten():
        ax.tick_params(axis="x", labelsize=tick_fontsize, rotation=45)
        ax.tick_params(axis="y", labelsize=tick_fontsize)
        for label in ax.get_xticklabels():
            label.set_horizontalalignment("right")

    plt.tight_layout()

    if save_plots:
        plt.savefig(f"{output_prefix}_barplots_by_identity.png", dpi=plot_dpi, bbox_inches="tight")
        plt.savefig(f"{output_prefix}_barplots_by_identity.pdf", bbox_inches="tight")

    plt.show()

    return count_table, freq_table, plot_df, df_focal


# ============================================================
# RUN
# ============================================================
results = {}

for focal_gene in focal_markers:
    print("\n" + "=" * 45)
    print(f"Running analysis for {focal_gene}+ cells")
    print("=" * 45)

    count_table, freq_table, plot_df, df_focal = compute_focal_positive_panels(
        adata=adata,
        focal_gene=focal_gene,
        group_col=group_col,
        genes=genes,
        positive_threshold=positive_threshold,
        group_order=group_order,
        normalization_mode=normalization_mode,
        save_tables=save_tables,
        save_plots=save_plots,
        output_prefix=f"{focal_gene}_positive_panel",
        stacked_palette_name=stacked_palette_name,
        normal_palette_name=normal_palette_name,
        skip_lightest_red=skip_lightest_red,
        plot_dpi=plot_dpi,
        stacked_figsize=stacked_figsize,
        facet_height=facet_height,
        facet_aspect=facet_aspect,
        title_fontsize=title_fontsize,
        label_fontsize=label_fontsize,
        tick_fontsize=tick_fontsize,
        legend_fontsize=legend_fontsize,
        legend_title_fontsize=legend_title_fontsize,
        facet_title_fontsize=facet_title_fontsize,
    )

    results[focal_gene] = {
        "counts": count_table,
        "frequencies": freq_table,
        "plot_df": plot_df,
        "cells": df_focal,
    }

    print(f"\nCounts for {focal_gene}+ cells:")
    print(count_table)

    print(f"\nFrequencies (%) for {focal_gene}+ cells:")
    print(freq_table.round(2))