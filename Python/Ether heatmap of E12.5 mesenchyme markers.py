# -*- coding: utf-8 -*-
"""
Created on Wed Jun 17 16:14:15 2026

@author: Djouad
"""

# ============================================================
# TOP LEIDEN MARKERS + CLUSTER MEAN EXPRESSION + SCALED HEATMAP
#
# Features:
# - Clusters are rows
# - Marker genes are columns
# - Repeated genes are retained
# - Heatmap labels show only gene symbols
# - Mean expression is scaled gene-by-gene across clusters
# - Plotting is handled by a reusable function
# - Nothing is saved to disk
# ============================================================

import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# 1. USER SETTINGS
# ============================================================

# Use this line when loading from an h5ad file:
#adata = sc.read_h5ad("your_anndata_file.h5ad")

# If adata is already loaded in memory, remove or comment out
# the previous line.

cluster_key = "leiden"
expression_layer = "spliced_norm_log1p"

number_of_markers = 3
marker_test_method = "wilcoxon"

# Marker filters
minimum_log_fold_change = 0.0

# Use None to disable adjusted p-value filtering
maximum_adjusted_pvalue = 0.05


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def natural_sort(values):
    """
    Sort numeric labels numerically and nonnumeric labels
    alphabetically.
    """

    def sort_key(value):
        value = str(value)

        try:
            return (0, float(value))
        except ValueError:
            return (1, value)

    return sorted(values, key=sort_key)


def plot_scaled_marker_heatmap(
    scaled_expression,
    marker_groups,
    figsize=(14, 8),
    title="Scaled mean expression of top Leiden markers",
    xlabel="Marker gene",
    ylabel="Leiden cluster",
    title_fontsize=14,
    axis_fontsize=12,
    gene_fontsize=9,
    cluster_fontsize=10,
    gene_rotation=90,
    vmin=-2,
    vmax=2,
    colorbar_label="Z-score of cluster mean expression",
    show_marker_group_separators=True,
    show_cluster_grid=True,
):
    """
    Plot a scaled cluster-mean expression heatmap.

    Parameters
    ----------
    scaled_expression : pandas.DataFrame
        Rows must be clusters and columns must be marker genes.
        Duplicate gene names are supported.

    marker_groups : list-like
        Cluster that originally contributed each marker column.
        Must have the same length as scaled_expression.columns.
        Used only to draw separators between marker groups.

    figsize : tuple
        Figure size in inches, for example (14, 8).

    title : str
        Heatmap title.

    xlabel, ylabel : str
        Axis labels.

    title_fontsize : float
        Title font size.

    axis_fontsize : float
        Axis-label font size.

    gene_fontsize : float
        Gene-symbol font size.

    cluster_fontsize : float
        Leiden-cluster font size.

    gene_rotation : float
        Rotation of gene symbols.

    vmin, vmax : float
        Heatmap display limits.

    colorbar_label : str
        Colorbar title.

    show_marker_group_separators : bool
        Draw vertical lines between the marker sets selected
        for different Leiden clusters.

    show_cluster_grid : bool
        Draw horizontal lines between cluster rows.

    Returns
    -------
    fig, ax
        Matplotlib figure and axes objects.
    """

    if scaled_expression.shape[1] != len(marker_groups):
        raise ValueError(
            "marker_groups must contain one value for every "
            "column in scaled_expression."
        )

    fig, ax = plt.subplots(figsize=figsize)

    heatmap = ax.imshow(
        scaled_expression.to_numpy(dtype=float),
        aspect="auto",
        interpolation="nearest",
        vmin=vmin,
        vmax=vmax,
    )

    # Gene symbols
    ax.set_xticks(
        np.arange(scaled_expression.shape[1])
    )

    ax.set_xticklabels(
        scaled_expression.columns.astype(str),
        rotation=gene_rotation,
        ha="center",
        fontsize=gene_fontsize,
    )

    # Cluster labels
    ax.set_yticks(
        np.arange(scaled_expression.shape[0])
    )

    ax.set_yticklabels(
        scaled_expression.index.astype(str),
        fontsize=cluster_fontsize,
    )

    ax.set_xlabel(
        xlabel,
        fontsize=axis_fontsize,
    )

    ax.set_ylabel(
        ylabel,
        fontsize=axis_fontsize,
    )

    ax.set_title(
        title,
        fontsize=title_fontsize,
    )

    colorbar = fig.colorbar(
        heatmap,
        ax=ax,
        fraction=0.03,
        pad=0.02,
    )

    colorbar.set_label(
        colorbar_label,
        fontsize=axis_fontsize,
    )

    # Separate the marker sets belonging to each source cluster.
    # The labels still show only the gene symbols.
    if show_marker_group_separators:
        marker_groups = [
            str(group)
            for group in marker_groups
        ]

        for position in range(1, len(marker_groups)):
            if (
                marker_groups[position]
                != marker_groups[position - 1]
            ):
                ax.axvline(
                    position - 0.5,
                    linewidth=1,
                )

    if show_cluster_grid:
        for position in range(
            1,
            scaled_expression.shape[0],
        ):
            ax.axhline(
                position - 0.5,
                linewidth=0.25,
            )

    fig.tight_layout()

    return fig, ax


# ============================================================
# 3. VALIDATE THE ANNDATA OBJECT
# ============================================================

if cluster_key not in adata.obs.columns:
    raise KeyError(
        f"'{cluster_key}' was not found in adata.obs.\n"
        f"Available obs columns:\n"
        f"{list(adata.obs.columns)}"
    )

if expression_layer not in adata.layers:
    raise KeyError(
        f"'{expression_layer}' was not found in adata.layers.\n"
        f"Available layers:\n"
        f"{list(adata.layers.keys())}"
    )

if not adata.var_names.is_unique:
    raise ValueError(
        "adata.var_names contains duplicate gene names. "
        "Run adata.var_names_make_unique() first."
    )


# ============================================================
# 4. REMOVE CELLS WITHOUT CLUSTER ASSIGNMENTS
# ============================================================

missing_cluster_mask = adata.obs[cluster_key].isna()

if missing_cluster_mask.any():
    print(
        f"Removing {missing_cluster_mask.sum()} cells "
        f"without a '{cluster_key}' assignment."
    )

    adata = adata[
        ~missing_cluster_mask
    ].copy()


# Convert Leiden labels to strings
adata.obs[cluster_key] = (
    adata.obs[cluster_key]
    .astype(str)
)


# ============================================================
# 5. ORDER THE CLUSTERS
# ============================================================

cluster_names = natural_sort(
    adata.obs[cluster_key]
    .unique()
    .tolist()
)

adata.obs[cluster_key] = pd.Categorical(
    adata.obs[cluster_key],
    categories=cluster_names,
    ordered=True,
)

print("Cells per cluster:")

print(
    adata.obs[cluster_key]
    .value_counts(sort=False)
    .reindex(cluster_names)
)


# ============================================================
# 6. PREPARE THE MATRIX FOR MARKER TESTING
# ============================================================

# Work on a copy so the original adata.X is not changed.
adata_markers = adata.copy()

# Scanpy's rank_genes_groups operates on X.
adata_markers.X = (
    adata_markers.layers[
        expression_layer
    ].copy()
)

# Prevent Scanpy from automatically using adata.raw.
adata_markers.raw = None


# ============================================================
# 7. RANK MARKERS FOR EVERY LEIDEN CLUSTER
# ============================================================

sc.tl.rank_genes_groups(
    adata_markers,
    groupby=cluster_key,
    reference="rest",
    method=marker_test_method,
    use_raw=False,
    pts=True,
    key_added="leiden_marker_ranking",
)


all_markers = sc.get.rank_genes_groups_df(
    adata_markers,
    group=None,
    key="leiden_marker_ranking",
)

all_markers["group"] = (
    all_markers["group"]
    .astype(str)
)


# ============================================================
# 8. FILTER THE MARKERS
# ============================================================

filtered_markers = all_markers.loc[
    all_markers["names"].notna()
    & all_markers["scores"].notna()
    & (all_markers["scores"] > 0)
].copy()


if "logfoldchanges" in filtered_markers.columns:
    filtered_markers = filtered_markers.loc[
        filtered_markers[
            "logfoldchanges"
        ].fillna(-np.inf)
        > minimum_log_fold_change
    ].copy()


if maximum_adjusted_pvalue is not None:
    filtered_markers = filtered_markers.loc[
        filtered_markers["pvals_adj"].notna()
        & (
            filtered_markers["pvals_adj"]
            <= maximum_adjusted_pvalue
        )
    ].copy()


filtered_markers["group"] = pd.Categorical(
    filtered_markers["group"],
    categories=cluster_names,
    ordered=True,
)


sort_columns = [
    "group",
    "scores",
]

ascending_values = [
    True,
    False,
]


if "logfoldchanges" in filtered_markers.columns:
    sort_columns.append(
        "logfoldchanges"
    )

    ascending_values.append(
        False
    )


filtered_markers = filtered_markers.sort_values(
    sort_columns,
    ascending=ascending_values,
)


# ============================================================
# 9. SELECT TOP MARKERS PER CLUSTER
# ============================================================

# Genes repeated across different clusters are intentionally retained.
top_markers = (
    filtered_markers
    .groupby(
        "group",
        observed=False,
        sort=False,
    )
    .head(number_of_markers)
    .reset_index(drop=True)
)


top_markers["group"] = (
    top_markers["group"]
    .astype(str)
)


if top_markers.empty:
    raise ValueError(
        "No genes passed the marker filters. "
        "Try setting maximum_adjusted_pvalue = None."
    )


# ============================================================
# 10. CHECK THAT EACH CLUSTER HAS ENOUGH MARKERS
# ============================================================

marker_counts = (
    top_markers
    .groupby("group")
    .size()
    .reindex(
        cluster_names,
        fill_value=0,
    )
)


clusters_with_too_few_markers = marker_counts.loc[
    marker_counts < number_of_markers
]


if not clusters_with_too_few_markers.empty:
    print(
        "\nThe following clusters have fewer than "
        f"{number_of_markers} markers after filtering:"
    )

    print(
        clusters_with_too_few_markers
    )

    print(
        "\nSet maximum_adjusted_pvalue = None "
        "to use the highest-ranked positive genes "
        "without an adjusted p-value cutoff."
    )


# ============================================================
# 11. RETAIN REPEATED GENES
# ============================================================

# Only gene symbols will be displayed.
# Duplicate names are allowed as DataFrame columns.
marker_genes = (
    top_markers["names"]
    .astype(str)
    .tolist()
)

# This records the cluster that contributed each marker.
# It is used for visual separators, not for gene labels.
marker_groups = (
    top_markers["group"]
    .astype(str)
    .tolist()
)


# ============================================================
# 12. DISPLAY THE TOP-MARKER TABLE
# ============================================================

marker_columns = [
    column
    for column in [
        "group",
        "names",
        "scores",
        "logfoldchanges",
        "pvals_adj",
        "pct_nz_group",
        "pct_nz_reference",
    ]
    if column in top_markers.columns
]


print("\nTop markers:")

print(
    top_markers[
        marker_columns
    ].to_string(index=False)
)


# ============================================================
# 13. EXTRACT EXPRESSION FOR THE MARKER GENES
# ============================================================

gene_indices = (
    adata.var_names
    .get_indexer(marker_genes)
)


if np.any(gene_indices < 0):
    missing_genes = [
        marker_genes[position]
        for position in np.flatnonzero(
            gene_indices < 0
        )
    ]

    raise ValueError(
        "The following markers were not found "
        f"in adata.var_names:\n{missing_genes}"
    )


# Repeated indices are valid and intentional.
marker_expression = (
    adata.layers[expression_layer][
        :,
        gene_indices,
    ]
)


# ============================================================
# 14. CALCULATE MEAN EXPRESSION PER CLUSTER
# ============================================================

# Rows: Leiden clusters
# Columns: marker gene symbols
#
# Duplicate column names are retained when the same gene
# is a top marker for more than one cluster.
mean_expression = pd.DataFrame(
    index=cluster_names,
    columns=marker_genes,
    dtype=float,
)


cluster_assignments = (
    adata.obs[cluster_key]
    .astype(str)
    .to_numpy()
)


for cluster in cluster_names:
    cluster_mask = (
        cluster_assignments
        == str(cluster)
    )

    cluster_matrix = marker_expression[
        cluster_mask,
        :
    ]

    if cluster_matrix.shape[0] == 0:
        raise ValueError(
            f"Cluster '{cluster}' contains no cells."
        )

    cluster_means = np.asarray(
        cluster_matrix.mean(axis=0)
    ).ravel()

    # Use iloc because duplicate gene-name columns are allowed.
    row_position = mean_expression.index.get_loc(
        str(cluster)
    )

    mean_expression.iloc[
        row_position,
        :
    ] = cluster_means


mean_expression.index.name = (
    "leiden_cluster"
)

mean_expression.columns.name = (
    "gene"
)


print("\nMean expression:")
print(mean_expression)


# ============================================================
# 15. SCALE THE CLUSTER MEANS
# ============================================================

# Each marker column is scaled across clusters:
#
# z = (cluster mean - mean across clusters)
#     / standard deviation across clusters

column_means = (
    mean_expression.mean(axis=0)
)

column_standard_deviations = (
    mean_expression.std(
        axis=0,
        ddof=0,
    )
)


# Replace zero standard deviations to avoid division by zero.
safe_standard_deviations = (
    column_standard_deviations
    .replace(0, np.nan)
)


scaled_mean_expression = (
    mean_expression
    .subtract(
        column_means,
        axis=1,
    )
    .divide(
        safe_standard_deviations,
        axis=1,
    )
    .fillna(0)
)


scaled_mean_expression.index.name = (
    "leiden_cluster"
)

scaled_mean_expression.columns.name = (
    "gene"
)


print("\nScaled mean expression:")
print(scaled_mean_expression)


# ============================================================
# 16. PLOT THE HEATMAP
# ============================================================

fig, ax = plot_scaled_marker_heatmap(
    scaled_expression=scaled_mean_expression,
    marker_groups=marker_groups,

    # Edit plot size here
    figsize=(10, 4),

    title=(
        "Scaled mean expression "
        "of top Leiden markers"
    ),

    xlabel="Marker gene",
    ylabel="Cluster",

    title_fontsize=14,
    axis_fontsize=12,
    gene_fontsize=9,
    cluster_fontsize=10,

    gene_rotation=90,

    vmin=-2,
    vmax=2,

    show_marker_group_separators=True,
    show_cluster_grid=True,
)


plt.show()