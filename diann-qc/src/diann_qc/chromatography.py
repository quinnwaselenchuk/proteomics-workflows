"""Chromatography QC: retention time stability and peak widths."""

import matplotlib.pyplot as plt
import polars as pl

from diann_qc.plotting import plot_per_run

# column in the per-run table -> label for the plot
CHROM_METRICS = {
    "rt_shift_median": "RT shift vs.\nother runs (min)",
    "rt_error_iqr": "RT error vs.\nprediction, IQR (min)",
    "fwhm_median_s": "median FWHM (s)",
    "gradient_end": "RT of last 1%\nof IDs (min)",
}


def chromatography_per_run(lf: pl.LazyFrame, min_run_fraction: float = 0.5) -> pl.DataFrame:
    """Per-run retention time stability and peak width.

    RT shift only uses precursors identified in at least `min_run_fraction` of runs,
    so every run is compared on (largely) the same peptides.
    """
    n_runs = lf.select(pl.col("Run").n_unique()).collect().item()
    lf = lf.with_columns(rt_error=pl.col("RT") - pl.col("Predicted.RT"))

    rt_shift = (
        lf.with_columns(
            n_runs_detected=pl.col("Run").n_unique().over("Precursor.Id"),
            rt_typical=pl.col("RT").median().over("Precursor.Id"),
        )
        .filter(pl.col("n_runs_detected") >= min_run_fraction * n_runs)
        .group_by("Run")
        .agg(rt_shift_median=(pl.col("RT") - pl.col("rt_typical")).median())
    )

    summaries = lf.group_by("Run", "Run.Index").agg(
        rt_error_median=pl.col("rt_error").median(),
        rt_error_iqr=pl.col("rt_error").quantile(0.75) - pl.col("rt_error").quantile(0.25),
        fwhm_median_s=pl.col("FWHM").median() * 60,  # DIA-NN reports FWHM in minutes
        gradient_start=pl.col("RT").quantile(0.01),  # 1% / 99%: robust to a few stray IDs
        gradient_end=pl.col("RT").quantile(0.99),
    )

    return summaries.join(rt_shift, on="Run", how="left").collect()


def plot_chromatography_per_run(
    per_run: pl.DataFrame, title: str = "", color_by: str | None = "batch"
) -> plt.Figure:
    """Plot chromatography metrics against injection order."""
    return plot_per_run(per_run, CHROM_METRICS, title=title, color_by=color_by)