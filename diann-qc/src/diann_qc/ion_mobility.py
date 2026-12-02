"""Ion mobility QC (timsTOF): measured vs predicted 1/K0."""

import matplotlib.pyplot as plt
import polars as pl

from diann_qc.load import has_ion_mobility
from diann_qc.plotting import plot_per_run

IM_METRICS = {
    "im_error_median": "IM error vs. prediction,\nmedian (1/K0)",
    "im_error_iqr": "IM error vs. prediction,\nIQR (1/K0)",
}


def ion_mobility_per_run(lf: pl.LazyFrame) -> pl.DataFrame:
    """Per-run ion mobility error (measured - predicted 1/K0). Requires timsTOF data."""
    if not has_ion_mobility(lf):
        raise ValueError("report has no ion-mobility values (not timsTOF data?)")

    im_error = pl.col("IM") - pl.col("Predicted.IM")
    return (
        lf.group_by("Run", "Run.Index")
        .agg(
            im_error_median=im_error.median(),
            im_error_iqr=im_error.quantile(0.75) - im_error.quantile(0.25),
        )
        .collect()
    )


def plot_ion_mobility_per_run(
    per_run: pl.DataFrame,
    title: str = "",
    color_by: str | None = "batch",
    ylims: dict[str, tuple[float | None, float | None]] | None = None,
) -> plt.Figure:
    """Plot ion mobility metrics against injection order."""
    return plot_per_run(per_run, IM_METRICS, title=title, color_by=color_by, ylims=ylims)
