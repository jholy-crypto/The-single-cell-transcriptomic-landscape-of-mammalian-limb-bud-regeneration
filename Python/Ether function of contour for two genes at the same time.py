# -*- coding: utf-8 -*-
"""
Created on Tue May 26 16:06:47 2026

@author: Djouad
"""

# -*- coding: utf-8 -*-

import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
from scipy.spatial import cKDTree


def plot_two_gene_expression_density_umap(
    adata,
    genes=("Bdnf", "Msx1"),
    basis="bc_UMAP",
    layer=None,
    use_raw=False,
    thresholds=(0, 0),
    gridsize=250,
    bandwidth=None,
    min_cells=5,
    figsize=(10, 7),

    # Colors for the two genes
    cmaps=("Reds", "Blues"),
    contour_colors=("red", "blue"),
    contour_levels=10,
    contour_linewidth=1.6,

    # Transparency
    fill_alpha=0.45,
    cell_alpha=0.55,

    filled=True,
    show_cells=True,
    cell_size=18,

    # Seurat-like order = TRUE
    order_cells_by_expression=True,

    background=True,
    background_color="lightgray",
    background_size=4,
    background_alpha=0.35,

    panel_background="white",
    outside_background="white",

    density_background_percentile=5,
    mask_fill_to_cell_cloud=True,
    allow_contours_in_black_regions=True,
    cell_cloud_radius=None,

    show_colorbars=True,
    title=None,
    save=None,
    dpi=300,

    # Font-size controls
    axis_label_fontsize=14,
    tick_label_fontsize=12,
    title_fontsize=16,
    colorbar_label_fontsize=12,
    colorbar_tick_fontsize=10,
    legend_fontsize=12
):
    """
    Overlay expression-weighted density UMAPs for two genes.

    This version includes Seurat-like order=TRUE behavior:
    low-expression cells are plotted first and high-expression cells last.

    Parameters
    ----------
    adata : AnnData
        AnnData object.

    genes : tuple
        Two genes to plot, for example ("Bdnf", "Msx1").

    basis : str
        Embedding in adata.obsm.

    layer : str or None
        Layer to use for expression values.

    use_raw : bool
        If True, use adata.raw[:, gene].X.

    thresholds : tuple
        Expression threshold for each gene.

    cmaps : tuple
        Colormaps for the two genes.

    contour_colors : tuple
        Contour colors for the two genes.

    order_cells_by_expression : bool
        If True, mimics Seurat order=TRUE.
    """

    # -----------------------------
    # Checks
    # -----------------------------
    if len(genes) != 2:
        raise ValueError("Please provide exactly two genes, e.g. genes=('Bdnf', 'Msx1').")

    if len(thresholds) != 2:
        raise ValueError("Please provide exactly two thresholds, e.g. thresholds=(0, 0).")

    if len(cmaps) != 2:
        raise ValueError("Please provide exactly two colormaps, e.g. cmaps=('Reds', 'Blues').")

    if len(contour_colors) != 2:
        raise ValueError("Please provide exactly two contour colors, e.g. contour_colors=('red', 'blue').")

    if use_raw and layer is not None:
        raise ValueError("Use either use_raw=True OR layer='some_layer', not both.")

    # -----------------------------
    # Resolve basis name
    # -----------------------------
    possible_basis_keys = [
        basis,
        f"X_{basis}" if not basis.startswith("X_") else basis,
    ]

    basis_key = None

    for key in possible_basis_keys:
        if key in adata.obsm:
            basis_key = key
            break

    if basis_key is None:
        raise ValueError(
            f"Could not find basis '{basis}' in adata.obsm.\n"
            f"Tried: {possible_basis_keys}\n"
            f"Available embeddings are: {list(adata.obsm.keys())}"
        )

    # -----------------------------
    # Check genes and expression source
    # -----------------------------
    if use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True but adata.raw is None.")

        for gene in genes:
            if gene not in adata.raw.var_names:
                raise ValueError(f"{gene} not found in adata.raw.var_names.")

    else:
        for gene in genes:
            if gene not in adata.var_names:
                raise ValueError(f"{gene} not found in adata.var_names.")

        if layer is not None and layer not in adata.layers:
            raise ValueError(
                f"{layer} not found in adata.layers. "
                f"Available layers are: {list(adata.layers.keys())}"
            )

    # -----------------------------
    # Coordinates
    # -----------------------------
    coords = adata.obsm[basis_key]

    if coords.shape[1] < 2:
        raise ValueError(f"{basis_key} must have at least 2 dimensions.")

    x_all = coords[:, 0]
    y_all = coords[:, 1]

    xmin, xmax = x_all.min(), x_all.max()
    ymin, ymax = y_all.min(), y_all.max()

    xpad = (xmax - xmin) * 0.05
    ypad = (ymax - ymin) * 0.05

    xx, yy = np.mgrid[
        xmin - xpad:xmax + xpad:complex(gridsize),
        ymin - ypad:ymax + ypad:complex(gridsize)
    ]

    grid_points = np.vstack([xx.ravel(), yy.ravel()]).T

    # -----------------------------
    # Shared cell cloud mask
    # -----------------------------
    cell_cloud_mask = None

    if mask_fill_to_cell_cloud:
        cell_points = np.vstack([x_all, y_all]).T
        tree = cKDTree(cell_points)

        nearest_dist, _ = tree.query(grid_points, k=1)
        nearest_dist = nearest_dist.reshape(xx.shape)

        if cell_cloud_radius is None:
            nn_dist, _ = tree.query(cell_points, k=2)
            typical_spacing = np.nanmedian(nn_dist[:, 1])
            cell_cloud_radius = typical_spacing * 3.0

        cell_cloud_mask = nearest_dist <= cell_cloud_radius

    # -----------------------------
    # Helper: extract expression
    # -----------------------------
    def get_gene_expression(gene):
        if use_raw:
            expr = adata.raw[:, gene].X
        elif layer is not None:
            expr = adata[:, gene].layers[layer]
        else:
            expr = adata[:, gene].X

        if hasattr(expr, "toarray"):
            expr = expr.toarray().ravel()
        else:
            expr = np.asarray(expr).ravel()

        expr = np.asarray(expr, dtype=float)

        return expr

    # -----------------------------
    # Helper: compute KDE for one gene
    # -----------------------------
    def compute_gene_density(gene, threshold):
        expr = get_gene_expression(gene)

        valid = np.isfinite(expr)

        if threshold is not None:
            valid = valid & (expr > threshold)

        x = x_all[valid]
        y = y_all[valid]
        weights = expr[valid]

        weights = np.clip(weights, 0, None)

        keep = weights > 0
        x = x[keep]
        y = y[keep]
        weights = weights[keep]

        if len(weights) < min_cells:
            raise ValueError(
                f"Only {len(weights)} cells contribute to density for {gene}. "
                f"Lower threshold or min_cells."
            )

        weights = weights / weights.sum()

        kde = gaussian_kde(
            np.vstack([x, y]),
            weights=weights,
            bw_method=bandwidth
        )

        zz = kde(grid_points.T).reshape(xx.shape)

        zz_base_masked = zz.copy()

        if density_background_percentile is not None:
            cutoff = np.nanpercentile(
                zz_base_masked,
                density_background_percentile
            )
            zz_base_masked[zz_base_masked < cutoff] = np.nan

        zz_fill = zz_base_masked.copy()

        if mask_fill_to_cell_cloud and cell_cloud_mask is not None:
            zz_fill[~cell_cloud_mask] = np.nan

        if allow_contours_in_black_regions:
            zz_contour = zz_base_masked.copy()
        else:
            zz_contour = zz_fill.copy()

        return {
            "gene": gene,
            "expr": expr,
            "density_grid": zz,
            "fill_density_grid": zz_fill,
            "contour_density_grid": zz_contour,
            "n_contributing_cells": len(weights),
        }

    # -----------------------------
    # Compute both densities
    # -----------------------------
    gene_results = [
        compute_gene_density(genes[0], thresholds[0]),
        compute_gene_density(genes[1], thresholds[1]),
    ]

    # -----------------------------
    # Plot
    # -----------------------------
    fig, ax = plt.subplots(figsize=figsize)

    fig.patch.set_facecolor(outside_background)
    ax.set_facecolor(panel_background)

    if background:
        ax.scatter(
            x_all,
            y_all,
            s=background_size,
            c=background_color,
            alpha=background_alpha,
            linewidths=0
        )

    colorbar_handles = []

    # -----------------------------
    # Density layers and contours
    # -----------------------------
    for i, res in enumerate(gene_results):
        gene = res["gene"]

        if filled:
            cf = ax.contourf(
                xx,
                yy,
                res["fill_density_grid"],
                levels=50,
                cmap=cmaps[i],
                alpha=fill_alpha
            )

            colorbar_handles.append((cf, gene))

        ax.contour(
            xx,
            yy,
            res["contour_density_grid"],
            levels=contour_levels,
            colors=contour_colors[i],
            linewidths=contour_linewidth,
            alpha=0.95
        )

    # -----------------------------
    # Cell scatter with Seurat-like order=TRUE
    # -----------------------------
    if show_cells:
        for i, res in enumerate(gene_results):
            expr = res["expr"]
            gene = res["gene"]

            if thresholds[i] is not None:
                positive = expr > thresholds[i]
            else:
                positive = expr > 0

            x_plot = x_all[positive]
            y_plot = y_all[positive]
            expr_plot = expr[positive]

            if order_cells_by_expression:
                plot_order = np.argsort(expr_plot)
            else:
                plot_order = np.arange(len(expr_plot))

            ax.scatter(
                x_plot[plot_order],
                y_plot[plot_order],
                c=expr_plot[plot_order],
                s=cell_size,
                cmap=cmaps[i],
                linewidths=0,
                alpha=cell_alpha,
                label=gene
            )

    # -----------------------------
    # Colorbars
    # -----------------------------
    if show_colorbars and filled:
        for cf, gene in colorbar_handles:
            cbar = plt.colorbar(
                cf,
                ax=ax,
                fraction=0.046,
                pad=0.04
            )

            cbar.set_label(
                f"{gene}-weighted density",
                fontsize=colorbar_label_fontsize
            )

            cbar.ax.tick_params(
                labelsize=colorbar_tick_fontsize
            )

    # -----------------------------
    # Axis labels, ticks, title
    # -----------------------------
    ax.set_xlabel(
        "UMAP1",
        fontsize=axis_label_fontsize
    )

    ax.set_ylabel(
        "UMAP2",
        fontsize=axis_label_fontsize
    )

    ax.tick_params(
        axis="both",
        which="major",
        labelsize=tick_label_fontsize
    )

    if title is None:
        title = f"{genes[0]} and {genes[1]} expression-weighted density"

    ax.set_title(
        title,
        fontsize=title_fontsize
    )

    if show_cells:
        ax.legend(
            frameon=False,
            fontsize=legend_fontsize
        )

    plt.tight_layout()

    if save is not None:
        plt.savefig(
            save,
            dpi=dpi,
            bbox_inches="tight",
            facecolor=fig.get_facecolor()
        )

    plt.show()

    return {
        "basis_key": basis_key,
        "x_grid": xx,
        "y_grid": yy,
        "gene_results": gene_results,
        "cell_cloud_radius": cell_cloud_radius,
    }


result = plot_two_gene_expression_density_umap(
    adata,
    genes=("Shox2", "Msx1"),
    basis="bc_UMAP",
    use_raw=True,
    thresholds=(0, 0),

    cmaps=("Reds", "Blues"),
    contour_colors=("red", "blue"),

    panel_background="white",
    background_color="lightgray",

    fill_alpha=0.5,
    cell_alpha=0.5,
    cell_size=20,

    show_cells=True,
    order_cells_by_expression=True,

    contour_levels=10,
    contour_linewidth=1.8,

    axis_label_fontsize=20,
    tick_label_fontsize=16,
    title_fontsize=22,
    colorbar_label_fontsize=16,
    colorbar_tick_fontsize=14,
    legend_fontsize=14
)