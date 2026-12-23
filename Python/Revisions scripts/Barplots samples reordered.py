# -*- coding: utf-8 -*-
"""
Created on Tue Sep 29 17:36:59 2026

@author: Djouad
"""



import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import math

def plot_gene_positive_fraction_bar(
    adata,
    gene,
    threshold=0.0,
    group_col="sample",
    group_order=None,
    figsize=(6, 4),
    title=None,
    xlabel=None,
    ylabel=None,
    title_size=14,
    label_size=12,
    group_label_size=10,
    ytick_size=10,
    rotation=45,
    layer=None,
    use_raw=False,
    cmap="Reds",
    as_percent=True,
):
    x = adata.raw[:, gene].X if use_raw else (adata[:, gene].layers[layer] if layer else adata[:, gene].X)
    expr = x.toarray().ravel() if hasattr(x, "toarray") else np.ravel(x)

    df = adata.obs[[group_col]].copy()
    df["pos"] = expr > threshold

    frac = df.groupby(group_col, observed=False)["pos"].mean()
    if group_order is not None:
        frac = frac.reindex(group_order)
    frac = frac.dropna()

    colors = plt.cm.get_cmap(cmap)(np.linspace(0.35, 0.9, len(frac)))
    ax = frac.plot(kind="bar", color=colors, figsize=figsize)

    ax.set_title(title if title is not None else f"{gene}+ fraction (>{threshold})", fontsize=title_size)
    ax.set_xlabel(xlabel if xlabel is not None else group_col, fontsize=label_size)
    ax.set_ylabel(ylabel if ylabel is not None else ("Percent positive" if as_percent else "Fraction positive"), fontsize=label_size)

    ax.tick_params(axis="x", labelsize=group_label_size, rotation=rotation)
    ax.tick_params(axis="y", labelsize=ytick_size)

    if as_percent:
        max_percent = frac.max() * 100
        ymax_percent = max(10, math.ceil(max_percent / 10) * 10)
        ax.set_ylim(0, ymax_percent / 100)

        ticks_percent = np.arange(0, ymax_percent + 1, 10)
        ax.set_yticks(ticks_percent / 100)
        ax.set_yticklabels([str(int(t)) for t in ticks_percent])
    else:
        ymax = math.ceil(frac.max() * 10) / 10
        ax.set_ylim(0, ymax)

    plt.tight_layout()
    plt.show()


genes = ["Hoxd13", "Msx1", "Meis1"]


sample_order = ["E10.5 tf","E10.5 1hpa","E10.5 3hpa", "E10.5 uncut", "E12.5 tf", "E12.5 1hpa", "E12.5 3hpa", "E12.5 uncut"]

for g in genes:
    plot_gene_positive_fraction_bar(
        adata, g,
        threshold=0.0,
        group_order=["E10.5 tf","E10.5 1hpa","E10.5 3hpa", "E10.5 uncut", "E12.5 tf", "E12.5 1hpa", "E12.5 3hpa", "E12.5 uncut"],
        cmap="Reds",
        title=f"{g}+ fraction"
    )
    
    