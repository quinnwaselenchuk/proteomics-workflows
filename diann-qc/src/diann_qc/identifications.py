"""Protein ID counts per run."""

import matplotlib.pyplot as plt
import polars as pl
from diann_qc.plotting import scatter_by

# column in the per-run table -> label for the plot
ID_LEVELS = {
    "precursors": "Precursors",
    "peptides": "Peptides",
    "protein_groups": "Protein groups",
}


def ids_per_run(lf: pl.LazyFrame, pg_q_value: float = 0.01) -> pl.DataFrame:
    """Count precursors, peptides and protein groups identified in each run."""
    return (
        lf.group_by("Run", "Run.Index")
        .agg(
            precursors=pl.col("Precursor.Id").n_unique(),
            modified_peptides=pl.col("Modified.Sequence").n_unique(),
            peptides=pl.col("Stripped.Sequence").n_unique(),
            protein_groups=pl.col("Protein.Group")
            .filter(pl.col("PG.Q.Value") <= pg_q_value)
            .n_unique(),
            proteotypic_share=pl.col("Proteotypic").mean(),
        )
        .collect()
    )


def plot_ids_per_run(
    per_run: pl.DataFrame, title: str = "", color_by: str | None = "batch"
) -> plt.Figure:
    """Plot ID counts against injection order, one panel per level."""
    fig, axes = plt.subplots(len(ID_LEVELS), 1, figsize=(9, 8), sharex=True)

    for ax, (column, label) in zip(axes, ID_LEVELS.items()):
        # grey line in run order, so trends are easy to follow
        ax.plot(per_run["injection_order"], per_run[column],
                color="grey", linewidth=0.8, zorder=1)
        scatter_by(ax, per_run, "injection_order", column, color_by)
        ax.axhline(per_run[column].median(), color="black", linestyle="--", linewidth=0.8)
        ax.set_ylabel(label)

    if color_by is not None:
        # legend outside the panel
        axes[0].legend(title=color_by, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    axes[-1].set_xlabel("injection order")
    fig.suptitle(title)
    fig.tight_layout()
    return fig