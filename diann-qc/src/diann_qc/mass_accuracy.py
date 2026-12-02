"""Mass accuracy QC: MS1 and MS2 mass errors in ppm."""

import matplotlib.pyplot as plt
import polars as pl

from diann_qc.plotting import plot_per_run

MASS_METRICS = {
    "ms1_ppm_median": "MS1 error,\nmedian (ppm)",
    "ms1_ppm_abs_median": "MS1 error,\nmedian |ppm|",
    "ms2_ppm_median": "MS2 error,\nmedian (ppm)",
    "ms2_ppm_abs_median": "MS2 error,\nmedian |ppm|",
}


def mass_accuracy_per_run(lf: pl.LazyFrame) -> pl.DataFrame:
    """Per-run MS1 and MS2 mass errors in ppm.

    Signed medians show calibration offset/drift. Absolute medians show precision.
    Exact zeros and non-finite values (no measurement) are ignored.
    """
    # reusable expressions: the ppm column, keeping only real measurements
    ms1 = pl.col("ms1_ppm").filter(pl.col("ms1_ppm").is_finite() & (pl.col("ms1_ppm") != 0))
    ms2 = pl.col("ms2_ppm").filter(pl.col("ms2_ppm").is_finite() & (pl.col("ms2_ppm") != 0))

    return (
        lf.with_columns(
            ms1_ppm=pl.col("Ms1.Apex.Mz.Delta") / pl.col("Precursor.Mz") * 1e6,
            ms2_ppm=pl.col("Best.Fr.Mz.Delta") / pl.col("Best.Fr.Mz") * 1e6,
        )
        .group_by("Run", "Run.Index")
        .agg(
            ms1_ppm_median=ms1.median(),
            ms1_ppm_abs_median=ms1.abs().median(),
            ms2_ppm_median=ms2.median(),
            ms2_ppm_abs_median=ms2.abs().median(),
        )
        .collect()
    )


def plot_mass_accuracy_per_run(
    per_run: pl.DataFrame,
    title: str = "",
    color_by: str | None = "batch",
    ylims: dict[str, tuple[float | None, float | None]] | None = None,
) -> plt.Figure:
    """Plot mass accuracy metrics against injection order."""
    return plot_per_run(per_run, MASS_METRICS, title=title, color_by=color_by, ylims=ylims)
