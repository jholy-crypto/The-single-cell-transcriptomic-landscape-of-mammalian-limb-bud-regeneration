# -*- coding: utf-8 -*-
"""
Created on Mon May 25 19:37:06 2026

@author: Djouad
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

sample_order = ["ft", "1hpa", "3hpa", "uncut"]
sample_col = "group"
subpop_col = "subpopulations"


gene_for_heatmap = "Msx1"

# -----------------------------
# Extract gene expression
# -----------------------------
expr_hm = adata[:, gene_for_heatmap].X

if hasattr(expr_hm, "toarray"):
    expr_hm = expr_hm.toarray().ravel()
else:
    expr_hm = np.asarray(expr_hm).ravel()

# -----------------------------
# Build table
# -----------------------------
hm_df = adata.obs[[sample_col, subpop_col]].copy()
hm_df["_expr"] = expr_hm

hm_df = hm_df[hm_df[sample_col].isin(sample_order)].copy()

hm_df[sample_col] = pd.Categorical(
    hm_df[sample_col],
    categories=sample_order,
    ordered=True
)

# -----------------------------
# Mean expression: subpopulation x sample
# -----------------------------
mean_expr = hm_df.pivot_table(
    values="_expr",
    index=subpop_col,
    columns=sample_col,
    aggfunc="mean",
    observed=False
)

mean_expr = mean_expr.reindex(columns=sample_order)

mean_expr


import seaborn as sns

plt.figure(figsize=(7, max(4, 0.4 * mean_expr.shape[0])))

sns.heatmap(
    mean_expr,
    cmap="viridis",
    annot=False
)

plt.xlabel("Sample")
plt.ylabel("Subpopulation")
plt.title(f"Mean {gene_for_heatmap} expression by subpopulation and sample")

plt.tight_layout()
plt.show()













# -*- coding: utf-8 -*-
"""
Created on Mon May 25 19:37:06 2026

@author: Djouad
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import copy

sample_order = ["ft", "1hpa", "3hpa", "uncut"]
sample_col = "group"
subpop_col = "subpopulations"

gene_for_heatmap = "Msx1"

# -----------------------------
# Extract gene expression
# -----------------------------
expr_hm = adata[:, gene_for_heatmap].X

if hasattr(expr_hm, "toarray"):
    expr_hm = expr_hm.toarray().ravel()
else:
    expr_hm = np.asarray(expr_hm).ravel()

# -----------------------------
# Build table
# -----------------------------
hm_df = adata.obs[[sample_col, subpop_col]].copy()
hm_df["_expr"] = expr_hm

hm_df = hm_df[hm_df[sample_col].isin(sample_order)].copy()

hm_df[sample_col] = pd.Categorical(
    hm_df[sample_col],
    categories=sample_order,
    ordered=True
)

# -----------------------------
# Mean expression: subpopulation x sample
# Missing sample/subpopulation combinations stay NaN
# -----------------------------
mean_expr = hm_df.pivot_table(
    values="_expr",
    index=subpop_col,
    columns=sample_col,
    aggfunc="mean",
    observed=False
)

mean_expr = mean_expr.reindex(columns=sample_order)

# -----------------------------
# Make NaN / missing cells gray
# -----------------------------
cmap = copy.copy(plt.cm.viridis)
cmap.set_bad(color="lightgray")

plt.figure(figsize=(7, max(4, 0.4 * mean_expr.shape[0])))

sns.heatmap(
    mean_expr,
    cmap=cmap,
    annot=False,
    mask=mean_expr.isna(),  # tells seaborn these cells are missing
    cbar_kws={"label": f"Mean {gene_for_heatmap} expression"}
)

plt.xlabel("Sample")
plt.ylabel("Subpopulation")
plt.title(f"Mean {gene_for_heatmap} expression by subpopulation and sample")

plt.tight_layout()
plt.show()