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