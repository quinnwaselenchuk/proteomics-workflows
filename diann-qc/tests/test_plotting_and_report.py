"""Tests for the shared plots and the full pipeline."""

import matplotlib.pyplot as plt
import polars as pl
import pytest

from diann_qc.plotting import plot_per_run, scatter_by
from diann_qc.report import run_qc

PER_RUN = pl.DataFrame(
    {
        "Run": ["a", "b", "c"],
        "injection_order": [1, 2, 3],
        "batch": ["b1", "b1", "b2"],
        "group": ["A", "B", None],
        "x": [1.0, 2.0, 3.0],
        "y": [5.0, 6.0, 7.0],
    }
)


def test_scatter_by_rejects_unknown_option():
    fig, ax = plt.subplots()
    with pytest.raises(ValueError, match="color_by must be one of"):
        scatter_by(ax, PER_RUN, "injection_order", "x", color_by="groups")
    plt.close(fig)


@pytest.mark.parametrize("color_by", ["batch", "group", None])
def test_plot_per_run_panels_and_limits(color_by):
    fig = plot_per_run(
        PER_RUN, {"x": "metric x", "y": "metric y"}, color_by=color_by, ylims={"y": (0, 10)}
    )
    assert len(fig.axes) == 2  # one panel per metric
    assert fig.axes[1].get_ylim() == (0, 10)
    plt.close(fig)


@pytest.mark.filterwarnings("ignore:no metadata given")
def test_run_qc_end_to_end(report_path, tmp_path):
    out_dir = tmp_path / "qc_out"
    metrics = run_qc(report_path, output_dir=out_dir)

    assert (out_dir / "report_qc_plots.pdf").stat().st_size > 0
    assert (out_dir / "report_qc_metrics.csv").exists()
    assert metrics.height == 2
    assert "im_error_median" not in metrics.columns  # Orbitrap-like: no ion mobility page


@pytest.mark.filterwarnings("ignore:no metadata given")
def test_run_qc_adds_ion_mobility_for_timstof(pasef_report_path, tmp_path):
    metrics = run_qc(pasef_report_path, output_dir=tmp_path / "qc_out")
    assert "im_error_median" in metrics.columns
