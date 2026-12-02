"""Shared plotting helpers for the QC modules."""

import matplotlib.pyplot as plt
import numpy as np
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
    ylims: dict[str, tuple[float | None, float | None]] | None = None,
) -> plt.Figure:
    """Plot per-run metrics against injection order.

    `metrics` maps column names in `per_run` to y-axis labels.
    `ylims` optionally fixes the y-range per metric, e.g. {"fwhm_median_s": (0, 15)};
    use None for an automatic end, e.g. (0, None).
    """
    ylims = ylims or {}
    fig, axes = plt.subplots(
        len(metrics), 1, figsize=(9, 2.7 * len(metrics)), sharex=True, squeeze=False
    )
    axes = axes[:, 0]  # squeeze=False always gives a 2D grid so just take the single column

    for ax, (column, label) in zip(axes, metrics.items()):
        # grey line in run order, so trends are easy to follow
        ax.plot(per_run["injection_order"], per_run[column], color="grey", linewidth=0.8, zorder=1)
        scatter_by(ax, per_run, "injection_order", column, color_by)
        ax.axhline(per_run[column].median(), color="black", linestyle="--", linewidth=0.8)
        ax.set_ylabel(label)
        if column in ylims:
            ax.set_ylim(*ylims[column])

    if color_by is not None:
        # legend outside the panel
        axes[0].legend(title=color_by, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    axes[-1].set_xlabel("injection order")
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def plot_run_heatmap(
    profile: pl.DataFrame,
    value: str,
    label: str,
    title: str = "",
    diverging: bool = False,
    vlim: tuple[float, float] | None = None,
) -> plt.Figure:
    """Heatmap of `value` per run (rows, in injection order) and RT bin (columns).

    `vlim` optionally fixes the colour scale, e.g. (-1, 1), so plots of different
    datasets share one scale. For diverging values keep it symmetric so 0 stays white.
    """
    wide = profile.pivot(
        on="rt_bin", index=["injection_order", "sample", "batch"], values=value
    ).sort("injection_order")

    # pivoted columns are named after the bins so put them in numeric order
    bin_cols = sorted(
        (c for c in wide.columns if c not in ("injection_order", "sample", "batch")), key=float
    )
    matrix = wide.select(bin_cols).to_numpy()
    bins = np.array([float(c) for c in bin_cols])
    bin_width = np.diff(bins).min()

    if vlim is not None:
        vmin, vmax = vlim
    elif diverging:
        # symmetric around zero; 99th percentile so one outlier can't wash out the scale
        limit = np.nanpercentile(np.abs(matrix), 99)
        vmin, vmax = -limit, limit
    else:
        vmin, vmax = None, None  # matplotlib picks the range from the data

    n_rows = wide.height
    fig, ax = plt.subplots(figsize=(10, 0.18 * n_rows + 1.5))
    image = ax.imshow(
        matrix,
        aspect="auto",
        interpolation="nearest",
        extent=(bins[0], bins[-1] + bin_width, n_rows, 0),
        cmap="RdBu_r" if diverging else "viridis",
        vmin=vmin,
        vmax=vmax,
    )

    ax.set_yticks(np.arange(n_rows) + 0.5, labels=wide["sample"].to_list(), fontsize=6)

    # black line wherever the batch changes
    batches = wide["batch"].to_list()
    for row in range(1, n_rows):
        if batches[row] != batches[row - 1]:
            ax.axhline(row, color="black", linewidth=1)

    ax.set_xlabel("retention time (min)")
    ax.set_ylabel("run (injection order)")
    ax.set_title(title)
    # arrows on the colour bar when fixed limits may clip values
    fig.colorbar(image, ax=ax, label=label, extend="both" if vlim else "neither")
    fig.tight_layout()
    return fig
