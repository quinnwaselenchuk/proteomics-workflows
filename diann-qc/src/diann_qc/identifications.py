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


# per-run table level -> report column that identifies one feature at that level
LEVEL_COLUMNS = {
    "precursors": "Precursor.Id",
    "peptides": "Stripped.Sequence",
    "protein_groups": "Protein.Group",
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


def detection_counts(
    lf: pl.LazyFrame, level: str = "precursors", pg_q_value: float = 0.01
) -> pl.DataFrame:
    """For each precursor, peptide or protein group, count the runs it was identified in."""
    if level not in LEVEL_COLUMNS:
        raise ValueError(f"level must be one of {list(LEVEL_COLUMNS)}, got {level!r}")

    if level == "protein_groups":
        lf = lf.filter(pl.col("PG.Q.Value") <= pg_q_value)

    column = LEVEL_COLUMNS[level]
    return lf.group_by(column).agg(n_runs=pl.col("Run").n_unique()).collect()


def plot_completeness(
    counts: pl.DataFrame, n_runs_total: int, level: str = "precursors", title: str = ""
) -> plt.Figure:
    """Histogram of detections per feature, plus how many features are found in >= x% of runs."""
    hist = (
        counts.group_by("n_runs")
        .agg(n_features=pl.len())
        .sort("n_runs")
        # features found in at least k runs = running total from the top down
        .with_columns(at_least=pl.col("n_features").cum_sum(reverse=True))
    )
    label = ID_LEVELS[level]
    n_complete = counts.filter(pl.col("n_runs") == n_runs_total).height

    fig, (ax_hist, ax_cum) = plt.subplots(1, 2, figsize=(11, 4))

    ax_hist.bar(hist["n_runs"], hist["n_features"], color="tab:blue")
    ax_hist.set_xlabel("number of runs identified in")
    ax_hist.set_ylabel(label)

    ax_cum.plot(hist["n_runs"] / n_runs_total * 100, hist["at_least"],
                marker="o", markersize=3, color="tab:blue")
    ax_cum.set_xlabel("identified in at least x% of runs")
    ax_cum.set_ylabel(label)
    ax_cum.set_ylim(bottom=0)

    fig.suptitle(f"{title}\n{n_complete:,} {label.lower()} identified in all {n_runs_total} runs")
    fig.tight_layout()
    return fig