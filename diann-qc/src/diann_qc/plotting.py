"""Shared plotting helpers for the QC modules."""

import matplotlib.pyplot as plt
import polars as pl

COLOR_OPTIONS = ("batch", "group", None)


def scatter_by(
    ax: plt.Axes, df: pl.DataFrame, x: str, y: str, color_by: str | None = "batch"
) -> None:
    """Scatter y against x on `ax`, one colour per level of `color_by` (one colour if None)."""
    if color_by not in COLOR_OPTIONS:
        raise ValueError(f"color_by must be one of {COLOR_OPTIONS}, got {color_by!r}")

    if color_by is None:
        ax.scatter(df[x], df[y], color="tab:blue", s=25, zorder=2)
        return

    # empty cells in the sample sheet get their own visible level
    df = df.with_columns(pl.col(color_by).fill_null("not set"))

    # sorted levels -> the same group always gets the same colour in every plot
    for level in df[color_by].unique().sort():
        subset = df.filter(pl.col(color_by) == level)
        ax.scatter(subset[x], subset[y], label=level, s=25, zorder=2)


def plot_per_run(
    per_run: pl.DataFrame,
    metrics: dict[str, str],
    title: str = "",
    color_by: str | None = "batch",
) -> plt.Figure:
    """Plot per-run metrics against injection order.

    `metrics` maps column names in `per_run` to y-axis labels.
    """
    fig, axes = plt.subplots(
        len(metrics), 1, figsize=(9, 2.7 * len(metrics)), sharex=True, squeeze=False
    )
    axes = axes[:, 0]  # squeeze=False always gives a 2D grid so take the single column

    for ax, (column, label) in zip(axes, metrics.items()):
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