# -*- coding: utf-8 -*-
"""
Created on Mon May 25 16:43:01 2026

@author: Djouad
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
from scipy.spatial import cKDTree


def plot_gene_expression_density_umap(
    adata,
    gene="Msx1",
    basis="bc_UMAP",
    layer=None,
    threshold=None,
    gridsize=250,
    bandwidth=None,
    min_cells=5,
    figsize=(15, 8),
    cmap="viridis",
    contour_color="orange",
    contour_levels=14,
    contour_linewidth=1.5,
    filled=True,
    show_cells=True,
    cell_size=20,
    cell_alpha=0.55,
    background=True,
    background_color="gray",
    background_size=4,
    background_alpha=0.35,
    panel_background="black",
    outside_background="white",
    density_background_percentile=5,
    mask_fill_to_cell_cloud=True,
    allow_contours_in_black_regions=True,
    cell_cloud_radius=None,
    show_colorbar=True,
    title=None,
    save=None,
    dpi=300
):
    """
    Expression-weighted density UMAP with:
    - colored filled density only near real cells
    - black empty regions inside the plot panel
    - contour lines allowed to extend into black regions if desired
    """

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

    if gene not in adata.var_names:
        raise ValueError(f"{gene} not found in adata.var_names")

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

    # -----------------------------
    # Expression
    # -----------------------------
    if layer is None:
        expr = adata[:, gene].X
    else:
        expr = adata[:, gene].layers[layer]

    if hasattr(expr, "toarray"):
        expr = expr.toarray().ravel()
    else:
        expr = np.asarray(expr).ravel()

    expr = np.asarray(expr, dtype=float)

    # -----------------------------
    # Cells contributing to KDE
    # -----------------------------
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
            f"Only {len(weights)} cells contribute to density. "
            f"Lower threshold or min_cells."
        )

    weights = weights / weights.sum()

    # -----------------------------
    # Weighted KDE
    # -----------------------------
    kde = gaussian_kde(
        np.vstack([x, y]),
        weights=weights,
        bw_method=bandwidth
    )

    xmin, xmax = x_all.min(), x_all.max()
    ymin, ymax = y_all.min(), y_all.max()

    xpad = (xmax - xmin) * 0.05
    ypad = (ymax - ymin) * 0.05

    xx, yy = np.mgrid[
        xmin - xpad:xmax + xpad:complex(gridsize),
        ymin - ypad:ymax + ypad:complex(gridsize)
    ]

    grid_points = np.vstack([xx.ravel(), yy.ravel()]).T
    zz = kde(grid_points.T).reshape(xx.shape)

    # -----------------------------
    # Base low-density mask
    # -----------------------------
    zz_base_masked = zz.copy()

    if density_background_percentile is not None:
        cutoff = np.nanpercentile(zz_base_masked, density_background_percentile)
        zz_base_masked[zz_base_masked < cutoff] = np.nan

    # -----------------------------
    # Cell cloud mask for filled colors only
    # -----------------------------
    zz_fill = zz_base_masked.copy()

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
        zz_fill[~cell_cloud_mask] = np.nan

    # -----------------------------
    # Contour grid
    # -----------------------------
    if allow_contours_in_black_regions:
        # contours can pass through black regions
        zz_contour = zz_base_masked.copy()
    else:
        # contours only where filled density exists
        zz_contour = zz_fill.copy()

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

    if filled:
        cf = ax.contourf(
            xx,
            yy,
            zz_fill,
            levels=50,
            cmap=cmap,
            alpha=0.95
        )

        if show_colorbar:
            plt.colorbar(
                cf,
                ax=ax,
                label=f"{gene}-weighted density"
            )

    ax.contour(
        xx,
        yy,
        zz_contour,
        levels=contour_levels,
        colors=contour_color,
        linewidths=contour_linewidth,
        alpha=0.95
    )

    if show_cells:
        ax.scatter(
            x_all,
            y_all,
            c=expr,
            s=cell_size,
            cmap=cmap,
            linewidths=0,
            alpha=cell_alpha
        )

    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")

    if title is None:
        if threshold is None:
            title = f"{gene}"
        else:
            title = f"{gene}"

    ax.set_title(title)
    ax.set_aspect("equal", adjustable="box")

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
        "density_grid": zz,
        "fill_density_grid": zz_fill,
        "contour_density_grid": zz_contour,
        "x_grid": xx,
        "y_grid": yy,
        "n_contributing_cells": len(weights),
        "cell_cloud_radius": cell_cloud_radius
    }



result = plot_gene_expression_density_umap(
    adata,
    gene="App",
    basis="bc_UMAP",
    threshold=0,
    panel_background="white",
    contour_color="red",
    contour_levels=10,
    mask_fill_to_cell_cloud=True,
    allow_contours_in_black_regions=True,
    density_background_percentile=5,
    show_cells=True
)