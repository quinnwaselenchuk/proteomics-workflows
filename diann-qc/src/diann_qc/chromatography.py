"""Chromatography QC: retention time stability and peak widths."""

import matplotlib.pyplot as plt
import polars as pl

from diann_qc.plotting import plot_per_run, plot_run_heatmap

# column in the per-run table -> label for the plot
CHROM_METRICS = {
    "rt_shift_median": "RT shift vs.\nother runs (min)",
    "rt_error_iqr": "RT error vs.\nprediction, IQR (min)",
    "fwhm_median_s": "median FWHM (s)",
    "gradient_end": "RT of last 1%\nof IDs (min)",
}


# value in the gradient profile -> (colour-bar label, diverging colours?)
GRADIENT_VIEWS = {
    "n_ids": ("precursors per RT bin", False),
    "fwhm_median_s": ("median FWHM (s)", False),
    "rt_shift_median": ("RT shift vs. other runs (min)", True),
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
    per_run: pl.DataFrame,
    title: str = "",
    color_by: str | None = "batch",
    ylims: dict[str, tuple[float | None, float | None]] | None = None,
) -> plt.Figure:
    """Plot chromatography metrics against injection order."""
    return plot_per_run(per_run, CHROM_METRICS, title=title, color_by=color_by, ylims=ylims)


def gradient_profile(
    lf: pl.LazyFrame, bin_width: float = 2.0, min_run_fraction: float = 0.5
) -> pl.DataFrame:
    """Per run and RT bin: number of IDs, median FWHM and median RT shift."""
    n_runs = lf.select(pl.col("Run").n_unique()).collect().item()

    return (
        lf.with_columns(
            n_runs_detected=pl.col("Run").n_unique().over("Precursor.Id"),
            rt_typical=pl.col("RT").median().over("Precursor.Id"),
            rt_bin=(pl.col("RT") // bin_width) * bin_width,  # e.g. 25.3 -> 24.0 with 2-min bins
        )
        .with_columns(
            rt_shift=pl.col("RT") - pl.col("rt_typical"),
            is_common=pl.col("n_runs_detected") >= min_run_fraction * n_runs,
        )
        .group_by("Run", "Run.Index", "rt_bin")
        .agg(
            n_ids=pl.len(),
            fwhm_median_s=pl.col("FWHM").median() * 60,
            rt_shift_median=pl.col("rt_shift").filter(pl.col("is_common")).median(),
        )
        .collect()
    )


def plot_gradient_profile(
    profile: pl.DataFrame,
    value: str = "n_ids",
    title: str = "",
    vlim: tuple[float, float] | None = None,
) -> plt.Figure:
    """Heatmap of one gradient-profile value: runs as rows, RT bins as columns."""
    if value not in GRADIENT_VIEWS:
        raise ValueError(f"value must be one of {list(GRADIENT_VIEWS)}, got {value!r}")

    label, diverging = GRADIENT_VIEWS[value]
    return plot_run_heatmap(profile, value, label, title=title, diverging=diverging, vlim=vlim)
