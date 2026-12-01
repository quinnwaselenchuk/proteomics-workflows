"""Create and read the QC sample sheet (metadata)."""

from pathlib import Path

import polars as pl

METADATA_COLUMNS = ["run", "sample", "injection_order", "batch", "group"]


def guess_run_order(runs: pl.DataFrame) -> pl.DataFrame:
    """Guess acquisition order from run names: date prefix first, then the last number."""
    return (
        runs.with_columns(
            date=pl.col("Run").str.extract(r"^(\d{6,8})", 1),
            last_number=pl.col("Run").str.extract(r"(\d+)\D*$", 1).cast(pl.Int64),
        )
        .with_columns(
            # 231026 (YYMMDD) -> 20231026, so 6- and 8-digit dates sort together
            date=pl.when(pl.col("date").str.len_chars() == 6)
            .then(pl.concat_str([pl.lit("20"), pl.col("date")]))
            .otherwise(pl.col("date"))
        )
        .sort("date", "last_number", "Run.Index", nulls_last=True)
        .with_row_index("injection_order", offset=1)
    )


def write_metadata_template(lf: pl.LazyFrame, out_path: str | Path) -> pl.DataFrame:
    """Write a QC sample sheet with one row per run, pre-filled where possible."""
    out_path = Path(out_path)
    if out_path.exists():
        raise FileExistsError(f"{out_path} already exists. Not overwriting.")

    runs = lf.select("Run", "Run.Index").unique().collect()

    template = guess_run_order(runs).select(
        pl.col("Run").alias("run"),
        pl.lit("").alias("sample"),
        pl.col("injection_order"),
        pl.col("date").alias("batch"),
        pl.lit("").alias("group"),
    )
    template.write_csv(out_path)
    return template