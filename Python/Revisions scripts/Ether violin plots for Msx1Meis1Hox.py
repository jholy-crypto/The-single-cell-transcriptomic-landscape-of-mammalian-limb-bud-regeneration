# -*- coding: utf-8 -*-
"""
Created on Tue Sep 29 09:58:08 2026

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

adata = sc.read_h5ad(r"Z:/Jholy/my python objects/adata_prrx1_e10.5_pp_scv_model_annotated_final.h5ad")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.sparse import issparse



import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import sparse


def plot_gene_means(
    adata,
    gene,
    groupby="subpopulations",
    layer="spliced_norm_log1p",
    ascending=False,
    xlabel=None,
    ylabel=None,
    title=None,
    figsize=None,
    ax=None,
):
    """Plot ranked group means, including zeros, using saved Scanpy colors."""
    if not adata.var_names.is_unique:
        raise ValueError("adata.var_names must be unique.")
    if gene not in adata.var_names:
        raise ValueError(f"{gene!r} is not in adata.var_names.")
    if groupby not in adata.obs:
        raise ValueError(f"{groupby!r} is not in adata.obs.")
    if layer is not None and layer not in adata.layers:
        raise ValueError(f"{layer!r} is not in adata.layers.")

    groups = adata.obs[groupby]
    color_key = f"{groupby}_colors"

    # Saved Scanpy colors correspond to the original category order
    if not isinstance(groups.dtype, pd.CategoricalDtype):
        raise ValueError(
            f"adata.obs[{groupby!r}] must be categorical to reliably "
            "match the saved Scanpy colors."
        )
    if color_key not in adata.uns:
        raise ValueError(f"No saved colors found in adata.uns[{color_key!r}].")

    categories = groups.cat.categories
    colors = adata.uns[color_key]
    if len(categories) != len(colors):
        raise ValueError("The number of saved colors does not match the categories.")

    color_map = dict(zip(categories, colors))

    # Extract expression; layer=None uses adata.X
    subset = adata[:, [gene]]
    x = subset.X if layer is None else subset.layers[layer]
    x = x.toarray().ravel() if sparse.issparse(x) else np.asarray(x).ravel()
    x = x.astype(float)
    x[~np.isfinite(x)] = np.nan

    # Means include zeros; missing/non-finite values are excluded
    df = pd.DataFrame({"group": groups, "expression": x})
    means = (
        df.groupby("group", observed=True, sort=False)["expression"]
        .mean()
        .sort_values(ascending=ascending, kind="stable")
    )

    if ax is None:
        figsize = figsize or (7, max(3, len(means) * 0.45))
        _, ax = plt.subplots(figsize=figsize)

    positions = np.arange(len(means))
    ax.barh(
        positions,
        means.values,
        color=[color_map[group] for group in means.index],
    )
    ax.set_yticks(positions)
    ax.set_yticklabels(means.index.astype(str))
    ax.set_ylim(len(means) - 0.5, -0.5)

    ax.set(
        xlabel=f"Mean expression ({layer or 'X'})" if xlabel is None else xlabel,
        ylabel=groupby if ylabel is None else ylabel,
        title=gene if title is None else title,
    )
    ax.spines[["top", "right"]].set_visible(False)

    return ax, means



ax, means = plot_gene_means(
    adata,
    gene="Hoxd13",
    xlabel="Mean log-normalized expression",
    ylabel="Subpopulation",
)
ax.figure.tight_layout()
plt.show()





import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import sparse


def plot_ranked_violin(
    adata,
    gene,
    groupby="subpopulations",
    layer="spliced_norm_log1p",
    ascending=False,
    xlabel=None,
    ylabel=None,
    title=None,
    figsize=(7, 5),
    stripplot=True,
    size=1,
    jitter=True,
    ax=None,
):
    """Plot violins ranked by mean, including zeros, with saved Scanpy colors.

    stripplot: Show individual cells as dots.
    size:      Dot size.
    jitter:    Spread dots horizontally (True, False, or a numeric amount).
    ascending: If False, highest-mean group appears on the left.
    layer:     Expression layer; None uses adata.X.
    """
    if not adata.var_names.is_unique:
        raise ValueError("adata.var_names must be unique.")
    if gene not in adata.var_names:
        raise ValueError(f"{gene!r} is not in adata.var_names.")
    if groupby not in adata.obs:
        raise ValueError(f"{groupby!r} is not in adata.obs.")
    if layer is not None and layer not in adata.layers:
        raise ValueError(f"{layer!r} is not in adata.layers.")
    if size < 0:
        raise ValueError("size must be non-negative.")

    groups = adata.obs[groupby]
    color_key = f"{groupby}_colors"

    if not isinstance(groups.dtype, pd.CategoricalDtype):
        raise ValueError(f"adata.obs[{groupby!r}] must be categorical.")
    if color_key not in adata.uns:
        raise ValueError(f"No saved colors in adata.uns[{color_key!r}].")

    colors = adata.uns[color_key]
    if len(colors) != len(groups.cat.categories):
        raise ValueError("Saved colors do not match the group categories.")

    # Map colors before ranking to preserve each group's color
    color_map = dict(zip(groups.cat.categories, colors))

    subset = adata[:, [gene]]
    x = subset.X if layer is None else subset.layers[layer]
    x = x.toarray().ravel() if sparse.issparse(x) else np.asarray(x).ravel()

    df = pd.DataFrame({"group": groups, "expression": x})
    means = (
        df.groupby("group", observed=True)["expression"]
        .mean()
        .sort_values(ascending=ascending, kind="stable")
    )

    if ax is None:
        _, ax = plt.subplots(figsize=figsize)

    sc.pl.violin(
        adata,
        keys=gene,
        groupby=groupby,
        layer=layer,
        use_raw=False,
        order=means.index.tolist(),
        palette=color_map,
        stripplot=stripplot,
        size=size,
        jitter=jitter,
        rotation=90,
        ax=ax,
        show=False,
    )

    ax.set(
        xlabel=groupby if xlabel is None else xlabel,
        ylabel=f"Expression ({layer or 'X'})" if ylabel is None else ylabel,
        title=gene if title is None else title,
    )

    return ax, means


ax, means = plot_ranked_violin(
    adata,
    "Msx1",
    stripplot=True,
    size=1.5,
    jitter=0.25,
    xlabel="Subpopulation",
    ylabel="Log-normalized expression",
    title="Msx1",
)
ax.figure.tight_layout()
plt.show()



ax, means = plot_ranked_violin(
    adata,
    "Meis1",
    stripplot=True,
    size=1.5,
    jitter=0.25,
    xlabel="Subpopulation",
    ylabel="Log-normalized expression",
    title="Meis1",
)
ax.figure.tight_layout()
plt.show()



ax, means = plot_ranked_violin(
    adata,
    "Hoxd13",
    stripplot=True,
    size=1.5,
    jitter=0.25,
    xlabel="Subpopulation",
    ylabel="Log-normalized expression",
    title="Hoxd13",
)
ax.figure.tight_layout()
plt.show()










ax, means = plot_ranked_violin(
    adata,
    "Msx1",
    xlabel="Subpopulation",
    ylabel="Log-normalized expression",
    title="Msx1 expression ranked by mean",
    stripplot=True,
    size=1,
)
plt.show()