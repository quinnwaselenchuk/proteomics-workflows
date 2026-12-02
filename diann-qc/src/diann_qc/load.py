"""Load DIA-NN reports for QC."""

from pathlib import Path

import polars as pl

# check up front that columns needed for QC are present
REQUIRED_COLUMNS = [
    "Run",
    "Run.Index",
    "Precursor.Id",
    "Stripped.Sequence",
    "Modified.Sequence",
    "Precursor.Charge",
    "Precursor.Mz",
    "Protein.Group",
    "Proteotypic",
    "RT",
    "Predicted.RT",
    "RT.Start",
    "RT.Stop",
    "FWHM",
    "IM",
    "Predicted.IM",
    "Precursor.Quantity",
    "Ms1.Apex.Mz.Delta",
    "Best.Fr.Mz.Delta",
    "Best.Fr.Mz",
    "Normalisation.Factor",
    "Ms1.Total.Signal.Before",
    "Ms1.Profile.Corr",
    "Q.Value",
    "PG.Q.Value",
    "Decoy",
]


def load_report(path: str | Path, q_value: float = 0.01) -> pl.LazyFrame:
    """Lazy load a DIA-NN 2.x parquet report, keeping target precursors at q <= q_value."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"DIA-NN report not found: {path}")

    lf = pl.scan_parquet(path)

    missing = set(REQUIRED_COLUMNS) - set(lf.collect_schema().names())
    if missing:
        raise ValueError(f"report is missing expected columns: {sorted(missing)}")

    return (
        lf.select(REQUIRED_COLUMNS)
        .filter(pl.col("Decoy") == 0, pl.col("Q.Value") <= q_value)
        .drop("Decoy")
    )


def has_ion_mobility(lf: pl.LazyFrame) -> bool:
    """True if the report contains real ion-mobility values (e.g. timsTOF)."""
    im_max = lf.select(pl.col("IM").max()).collect().item()
    return im_max is not None and im_max > 0
