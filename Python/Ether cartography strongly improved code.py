# -*- coding: utf-8 -*-
"""
Created on Mon Jun  1 12:23:55 2026

@author: Djouad
"""

# -*- coding: utf-8 -*-
"""
Expression-weighted density UMAP plot for AnnData.

Supports:
- adata.X
- adata.layers[layer]
- adata.raw.X using use_raw=True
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
    use_raw=False,
    threshold=None,
    gridsize=250,
    bandwidth=None,
    min_cells=5,

    figsize=(10, 5),

    aspect="auto",
    adjustable="box",

    frameon=True,
    hide_axis_labels_when_frameoff=False,

    cmap="viridis",
    contour_color="orange",

    contour_levels=14,
    strongest_contours_only=True,
    n_strongest_contours=5,
    contour_linewidth=4,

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
    colorbar_fraction=0.046,
    colorbar_pad=0.04,

    title=None,
    save=None,
    dpi=300
):
    """
    Expression-weighted density UMAP.

    Parameters
    ----------
    adata : AnnData
        AnnData object.

    gene : str
        Gene to plot.

    basis : str
        Embedding basis. For example:
        - "bc_UMAP"
        - "umap"
        - "X_umap"

    layer : str or None
        Layer to use for expression.
        If None and use_raw=False, uses adata.X.

    use_raw : bool
        If True, uses adata.raw[:, gene].X.
        Cannot be used together with layer.

    threshold : float or None
        Only cells with expression > threshold contribute to the density.
        Example: threshold=0 keeps only expressing cells.

    gridsize : int
        Resolution of density grid.

    bandwidth : float, str, callable, or None
        Passed to scipy.stats.gaussian_kde as bw_method.

    min_cells : int
        Minimum number of positive/valid cells required for KDE.

    Returns
    -------
    dict
        Contains density grids, basis used, number of contributing cells, etc.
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

    # -----------------------------
    # Gene and expression source checks
    # -----------------------------
    if use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True, but adata.raw is None.")

        if gene not in adata.raw.var_names:
            raise ValueError(f"{gene} not found in adata.raw.var_names.")

        if layer is not None:
            raise ValueError(
                "You cannot use both use_raw=True and layer=... at the same time."
            )

    else:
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

    # -----------------------------
    # Expression
    # -----------------------------
    if use_raw:
        expr = adata.raw[:, gene].X
        expression_source = "adata.raw.X"
    elif layer is None:
        expr = adata[:, gene].X
        expression_source = "adata.X"
    else:
        expr = adata[:, gene].layers[layer]
        expression_source = f"adata.layers['{layer}']"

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
        cutoff = np.nanpercentile(
            zz_base_masked,
            density_background_percentile
        )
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
        zz_contour = zz_base_masked.copy()
    else:
        zz_contour = zz_fill.copy()

    # -----------------------------
    # Choose contour levels
    # -----------------------------
    if strongest_contours_only:
        valid_contour_values = zz_contour[np.isfinite(zz_contour)]

        if len(valid_contour_values) == 0:
            raise ValueError("No valid contour values found for contours.")

        contour_min = np.nanmin(valid_contour_values)
        contour_max = np.nanmax(valid_contour_values)

        all_contour_levels = np.linspace(
            contour_min,
            contour_max,
            contour_levels
        )

        n_keep = min(n_strongest_contours, len(all_contour_levels))
        contour_levels_to_plot = all_contour_levels[-n_keep:]

    else:
        contour_levels_to_plot = contour_levels

    # -----------------------------
    # Plot
    # -----------------------------
    fig, ax = plt.subplots(
        figsize=figsize,
        constrained_layout=True
    )

    fig.patch.set_facecolor(outside_background)
    ax.set_facecolor(panel_background)

    ax.set_frame_on(frameon)

    for spine in ax.spines.values():
        spine.set_visible(frameon)

    if not frameon:
        ax.set_xticks([])
        ax.set_yticks([])
        ax.tick_params(
            left=False,
            right=False,
            bottom=False,
            top=False,
            labelleft=False,
            labelbottom=False
        )

        if hide_axis_labels_when_frameoff:
            ax.set_xlabel("")
            ax.set_ylabel("")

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
            fig.colorbar(
                cf,
                ax=ax,
                label=f"{gene}-weighted density",
                fraction=colorbar_fraction,
                pad=colorbar_pad
            )

    ax.contour(
        xx,
        yy,
        zz_contour,
        levels=contour_levels_to_plot,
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

    # -----------------------------
    # Labels and title
    # -----------------------------
    if not (not frameon and hide_axis_labels_when_frameoff):
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")

    if title is None:
        if use_raw:
            title = f"{gene} | raw expression"
        elif layer is not None:
            title = f"{gene} | layer: {layer}"
        else:
            title = f"{gene} | adata.X"

    ax.set_title(title)

    ax.set_aspect(aspect, adjustable=adjustable)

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
        "expression_source": expression_source,
        "density_grid": zz,
        "fill_density_grid": zz_fill,
        "contour_density_grid": zz_contour,
        "x_grid": xx,
        "y_grid": yy,
        "n_contributing_cells": len(weights),
        "cell_cloud_radius": cell_cloud_radius,
        "contour_levels_to_plot": contour_levels_to_plot
    }


result = plot_gene_expression_density_umap(
    adata,
    gene="Msx1",
    basis="bc_UMAP",
    use_raw=True,
    threshold=0
)

gene = "Fos"

result = plot_gene_expression_density_umap(
    adata,
    gene=gene,
    basis="bc_UMAP",
    use_raw=True,
    threshold=0,
    
    figsize=(10, 6),
    aspect="auto",

    frameon=False,
    hide_axis_labels_when_frameoff=True,

    panel_background="white",
    contour_color="red",

    contour_levels=8,
    strongest_contours_only=True,
    n_strongest_contours=8,

    contour_linewidth=2,
    mask_fill_to_cell_cloud=True,
    allow_contours_in_black_regions=True,
    density_background_percentile=5,
    show_cells=True,

    colorbar_fraction=0.046,
    colorbar_pad=0.04,
    title = gene
)