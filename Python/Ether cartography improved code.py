# -*- coding: utf-8 -*-
"""
Created on Thu May 28 17:33:31 2026

@author: Djouad
"""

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

    # Figure size controls the full figure size
    figsize=(10, 5),

    # Frame/aspect controls
    # aspect="equal" keeps true UMAP proportions
    # aspect="auto" stretches the plot to fill the frame
    aspect="auto",
    adjustable="box",

    # Frame controls
    # frameon=True  -> show border + ticks + UMAP values
    # frameon=False -> hide border + ticks + UMAP values
    frameon=True,

    # If frameon=False, choose whether to also hide UMAP1/UMAP2 labels
    hide_axis_labels_when_frameoff=False,

    cmap="viridis",
    contour_color="orange",

    # Contour controls
    contour_levels=14,
    strongest_contours_only=True,
    n_strongest_contours=5,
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

    # Colorbar layout controls
    colorbar_fraction=0.046,
    colorbar_pad=0.04,

    title=None,
    save=None,
    dpi=300
):
    """
    Expression-weighted density UMAP with:
    - adjustable plotting frame
    - optional strongest-only contour layers
    - optional frame/tick/value hiding

    frameon=True:
        Shows the axes border, ticks, and UMAP numeric values.

    frameon=False:
        Hides the axes border, ticks, and UMAP numeric values.

    hide_axis_labels_when_frameoff=True:
        Also hides UMAP1 and UMAP2 labels when frameon=False.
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

    # Global normalization across all kept cells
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

    # -----------------------------
    # Frame and UMAP tick-value visibility
    # -----------------------------
    ax.set_frame_on(frameon)

    for spine in ax.spines.values():
        spine.set_visible(frameon)

    if not frameon:
        # Remove UMAP numeric values and tick marks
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

        # Optional: also remove UMAP1 and UMAP2 text labels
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
            cbar = fig.colorbar(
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
        title = f"{gene}"

    ax.set_title(title)

    # -----------------------------
    # Adjustable UMAP frame
    # -----------------------------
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
        "density_grid": zz,
        "fill_density_grid": zz_fill,
        "contour_density_grid": zz_contour,
        "x_grid": xx,
        "y_grid": yy,
        "n_contributing_cells": len(weights),
        "cell_cloud_radius": cell_cloud_radius,
        "contour_levels_to_plot": contour_levels_to_plot
    }


# -----------------------------
# Example usage
# -----------------------------
result = plot_gene_expression_density_umap(
    adata,
    gene="Msx1",
    basis="bc_UMAP",
    threshold=0,

    figsize=(8, 5),
    aspect="auto",

    # Show/hide frame + UMAP numeric values
    frameon=False,

    # False keeps UMAP1/UMAP2 labels.
    # True hides UMAP1/UMAP2 labels too.
    hide_axis_labels_when_frameoff=True,

    panel_background="white",
    contour_color="red",

    contour_levels=14,
    strongest_contours_only=True,
    n_strongest_contours=8,

    contour_linewidth=1.5,
    mask_fill_to_cell_cloud=True,
    allow_contours_in_black_regions=True,
    density_background_percentile=5,
    show_cells=True,

    colorbar_fraction=0.046,
    colorbar_pad=0.04
)