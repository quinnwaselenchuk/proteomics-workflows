"""Signal QC: MS1 signal, normalisation and intensity per run."""

import matplotlib.pyplot as plt
import polars as pl

from diann_qc.plotting import plot_per_run

SIGNAL_METRICS = {
    "ms1_total_signal": "total MS1 signal",
    "normalisation_factor": "DIA-NN normalisation\nfactor (median)",
    "log2_precursor_quantity": "precursor quantity,\nmedian (log2)",
    "ms1_profile_corr": "MS1 profile\ncorrelation (median)",
}


def signal_per_run(lf: pl.LazyFrame) -> pl.DataFrame:
    """Per-run signal metrics: total MS1 signal, normalisation, intensity and peak shape."""
    quantity = pl.col("Precursor.Quantity").filter(pl.col("Precursor.Quantity") > 0)

    return (
        lf.group_by("Run", "Run.Index")
        .agg(
            ms1_total_signal=pl.col("Ms1.Total.Signal.Before").median(),
            normalisation_factor=pl.col("Normalisation.Factor").median(),
            log2_precursor_quantity=quantity.log(2).median(),
            ms1_profile_corr=pl.col("Ms1.Profile.Corr").median(),
        )
        .collect()
    )


def plot_signal_per_run(
    per_run: pl.DataFrame,
    title: str = "",
    color_by: str | None = "batch",
    ylims: dict[str, tuple[float | None, float | None]] | None = None,
) -> plt.Figure:
    """Plot signal metrics against injection order."""
    return plot_per_run(per_run, SIGNAL_METRICS, title=title, color_by=color_by, ylims=ylims)
