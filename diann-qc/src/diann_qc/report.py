"""Run every QC module on one DIA-NN report and save the results."""

from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl
from matplotlib.backends.backend_pdf import PdfPages

from diann_qc.chromatography import (
    chromatography_per_run,
    gradient_profile,
    plot_chromatography_per_run,
    plot_gradient_profile,
)
from diann_qc.identifications import (
    detection_counts,
    ids_per_run,
    plot_completeness,
    plot_ids_per_run,
)
from diann_qc.ion_mobility import ion_mobility_per_run, plot_ion_mobility_per_run
from diann_qc.load import has_ion_mobility, load_report
from diann_qc.mass_accuracy import mass_accuracy_per_run, plot_mass_accuracy_per_run
from diann_qc.metadata import attach_metadata, read_metadata
from diann_qc.sequence import plot_sequence_per_run, sequence_per_run
from diann_qc.signal import plot_signal_per_run, signal_per_run


OUTPUT_DIR_NAME = "QC_metrics"  # default output folder, created next to the report


def save_figure(pdf: PdfPages, fig: plt.Figure) -> None:
    """Add a figure as a page of the PDF, then free its memory."""
    pdf.savefig(fig, bbox_inches="tight")  # keep legends outside the panels
    plt.close(fig)


def run_qc(
    report_path: str | Path,
    metadata_path: str | Path | None = None,
    output_dir: str | Path | None = None,
    color_by: str | None = "batch",
    title: str | None = None,
) -> pl.DataFrame:
    """Run all QC modules; save every plot to one PDF and all per-run metrics to a CSV.

    Output goes to `output_dir`, by default a QC_metrics folder next to the report.
    """
    report_path = Path(report_path)
    output_dir = Path(output_dir) if output_dir else report_path.parent / OUTPUT_DIR_NAME
    output_dir.mkdir(parents=True, exist_ok=True)
    output_pdf = output_dir / f"{report_path.stem}_qc_plots.pdf"
    output_csv = output_dir / f"{report_path.stem}_qc_metrics.csv"

    title = title or report_path.stem
    lf = load_report(report_path)

    runs = lf.select("Run").unique().collect()["Run"].to_list()
    meta = read_metadata(metadata_path, runs) if metadata_path else None

    tables = []
    with PdfPages(output_pdf) as pdf:

        def add_per_run_page(name, calculate, plot):
            """Calculate one module's per-run metrics, keep them, and add their plot."""
            print(f"  {name}...")
            metrics = calculate(lf)
            tables.append(metrics)
            per_run = attach_metadata(metrics, meta)
            save_figure(pdf, plot(per_run, title=f"{title}: {name}", color_by=color_by))

        add_per_run_page("identifications", ids_per_run, plot_ids_per_run)

        print("  completeness...")
        for level in ["precursors", "protein_groups"]:
            counts = detection_counts(lf, level)
            save_figure(pdf, plot_completeness(counts, len(runs), level=level, title=title))

        add_per_run_page("chromatography", chromatography_per_run, plot_chromatography_per_run)

        print("  gradient profile...")
        profile = attach_metadata(gradient_profile(lf), meta)
        for value in ["n_ids", "fwhm_median_s", "rt_shift_median"]:
            save_figure(pdf, plot_gradient_profile(profile, value, title=f"{title}: {value}"))

        add_per_run_page("mass accuracy", mass_accuracy_per_run, plot_mass_accuracy_per_run)
        add_per_run_page("signal", signal_per_run, plot_signal_per_run)
        add_per_run_page("sequence", sequence_per_run, plot_sequence_per_run)

        if has_ion_mobility(lf):
            add_per_run_page("ion mobility", ion_mobility_per_run, plot_ion_mobility_per_run)

    # one table with every per-run metric
    combined = tables[0]
    for table in tables[1:]:
        combined = combined.join(table, on=["Run", "Run.Index"])
    combined = attach_metadata(combined, meta)
    combined.write_csv(output_csv)

    print(f"saved to {output_dir}")
    return combined