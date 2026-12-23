import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def plot_gene_positive_stacked_composition(
    adata,
    gene="Msx1",
    threshold=0.5,
    sample_col="sample",
    subpop_col="subpopulations",
    sample_order=("ft", "1hpa", "3hpa", "uncut"),
    subpop_order=None,
    as_percent=True,
    figsize=(15, 8)
):
    # -----------------------------
    # Basic checks
    # -----------------------------
    if gene not in adata.var_names:
        raise ValueError(f"{gene} not found in adata.var_names")

    if sample_col not in adata.obs.columns:
        raise ValueError(f"{sample_col} not found in adata.obs.columns")

    if subpop_col not in adata.obs.columns:
        raise ValueError(f"{subpop_col} not found in adata.obs.columns")

    # -----------------------------
    # Extract gene expression
    # -----------------------------
    expr = adata[:, gene].X

    if hasattr(expr, "toarray"):
        expr = expr.toarray().ravel()
    else:
        expr = np.asarray(expr).ravel()

    # -----------------------------
    # Subset to desired sample groups first
    # -----------------------------
    obs = adata.obs[[sample_col, subpop_col]].copy()
    obs["_gene_expr"] = expr

    obs = obs[obs[sample_col].isin(sample_order)].copy()

    obs[sample_col] = pd.Categorical(
        obs[sample_col],
        categories=sample_order,
        ordered=True
    )

    # -----------------------------
    # Keep only gene-positive cells
    # -----------------------------
    obs_pos = obs[obs["_gene_expr"] > threshold].copy()

    # -----------------------------
    # Determine subpopulation order
    # -----------------------------
    if subpop_order is None:
        subpop_order = (
            obs[subpop_col]
            .dropna()
            .astype(str)
            .unique()
            .tolist()
        )

    # -----------------------------
    # Count subpopulations per sample
    # Robust even when sample has 0 positive cells
    # -----------------------------
    counts = pd.crosstab(
        obs_pos[sample_col],
        obs_pos[subpop_col]
    )

    counts = counts.reindex(
        index=sample_order,
        columns=subpop_order,
        fill_value=0
    )

    # -----------------------------
    # Convert to proportions safely
    # Samples with 0 positive cells stay all-zero
    # -----------------------------
    row_sums = counts.sum(axis=1)

    props = counts.div(
        row_sums.replace(0, np.nan),
        axis=0
    ).fillna(0)

    plot_df = props * 100 if as_percent else props

    # -----------------------------
    # Plot
    # -----------------------------
    ax = plot_df.plot(
        kind="bar",
        stacked=True,
        figsize=figsize
    )

    ylabel = (
        f"Percentage of {gene}+ cells"
        if as_percent else
        f"Proportion of {gene}+ cells"
    )

    ax.set_xlabel("Sample")
    ax.set_ylabel(ylabel)
    ax.set_title(
        f"Subpopulation composition of {gene}+ cells\n"
        f"{gene} expression > {threshold}"
    )

    ax.set_xticklabels(sample_order, rotation=0)

    ax.legend(
        title="Subpopulation",
        bbox_to_anchor=(1.05, 1),
        loc="upper left"
    )

    plt.tight_layout()
    plt.show()

    # -----------------------------
    # Helpful summary table
    # -----------------------------
    positive_cells_per_sample = row_sums.rename(f"n_{gene}_positive_cells")

    samples_without_positive_cells = positive_cells_per_sample[
        positive_cells_per_sample == 0
    ].index.tolist()

    if len(samples_without_positive_cells) > 0:
        print(
            "Samples with 0 positive cells:",
            samples_without_positive_cells
        )

    return {
        "positive_obs": obs_pos,
        "counts": counts,
        "proportions": props,
        "plot_values": plot_df,
        "positive_cells_per_sample": positive_cells_per_sample
    }


results = plot_gene_positive_stacked_composition(
    adata,
    gene="Msx1",
    threshold=0,
    sample_col="sample",
    subpop_col="subpopulations",
    sample_order=["E10.5 tf", "E10.5 1hpa", "E10.5 3hpa", "E10.5 uncut"],
    as_percent=True
)


adata
