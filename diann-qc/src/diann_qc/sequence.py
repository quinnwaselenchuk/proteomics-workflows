"""Sequence-level QC: charge states, missed cleavages, peptide length, Met oxidation."""

import matplotlib.pyplot as plt
import polars as pl

from diann_qc.plotting import plot_per_run

SEQUENCE_METRICS = {
    "mean_charge": "mean precursor\ncharge",
    "missed_cleavage_share": "share with >=1\nmissed cleavage",
    "median_length": "median peptide\nlength (aa)",
    "met_oxidation_share": "share of Met peptides\noxidised",
}


def sequence_per_run(lf: pl.LazyFrame) -> pl.DataFrame:
    """Per-run sequence metrics. Missed cleavages assume trypsin (K/R, not before P)."""
    seq = pl.col("Stripped.Sequence")
    # internal K/R (C-terminal residue dropped) minus those followed by P
    missed = seq.str.head(-1).str.count_matches("[KR]") - seq.str.count_matches("[KR]P")
    has_met = seq.str.contains("M")
    oxidised = pl.col("Modified.Sequence").str.contains("UniMod:35", literal=True)

    return (
        lf.group_by("Run", "Run.Index")
        .agg(
            mean_charge=pl.col("Precursor.Charge").mean(),
            missed_cleavage_share=(missed > 0).mean(),
            median_length=seq.str.len_chars().median(),
            met_oxidation_share=oxidised.filter(has_met).mean(),
        )
        .collect()
    )


def plot_sequence_per_run(
    per_run: pl.DataFrame,
    title: str = "",
    color_by: str | None = "batch",
    ylims: dict[str, tuple[float | None, float | None]] | None = None,
) -> plt.Figure:
    """Plot sequence metrics against injection order."""
    return plot_per_run(per_run, SEQUENCE_METRICS, title=title, color_by=color_by, ylims=ylims)
