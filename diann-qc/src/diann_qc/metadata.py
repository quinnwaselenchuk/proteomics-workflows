"""Create and read the QC sample sheet (metadata)."""

import warnings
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


def read_metadata(path: str | Path, report_runs: list[str]) -> pl.DataFrame:
    """Read a fully populated QC sample sheet and check it against the runs in the report."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"metadata file not found: {path}")

    # utf-8-sig drops the invisible marker Excel puts at the start of "CSV UTF-8" files
    text = path.read_text(encoding="utf-8-sig")
    header = text.splitlines()[0]
    # Excel with European settings can save CSVs with ";" instead of ","
    separator = ";" if header.count(";") > header.count(",") else ","

    meta = pl.read_csv(
        text.encode(),
        separator=separator,
        schema_overrides={
            "run": pl.String,
            "sample": pl.String,
            "injection_order": pl.Int64,
            "batch": pl.String,
            "group": pl.String,
        },
    )

    missing_cols = set(METADATA_COLUMNS) - set(meta.columns)
    if missing_cols:
        raise ValueError(f"metadata is missing columns: {sorted(missing_cols)}")

    # collect every problem first, so you can fix them all in one Excel session
    problems = []
    if meta["run"].is_duplicated().any():
        problems.append("duplicated run names")
    if meta["injection_order"].null_count() > 0:
        problems.append("empty injection_order values")
    if meta["injection_order"].is_duplicated().any():
        problems.append("duplicated injection_order values")
    missing_runs = set(report_runs) - set(meta["run"])
    if missing_runs:
        problems.append(f"runs in the report but not in the metadata: {sorted(missing_runs)}")
    if problems:
        raise ValueError("metadata problems:\n- " + "\n- ".join(problems))

    extra_runs = set(meta["run"]) - set(report_runs)
    if extra_runs:
        warnings.warn(
            f"ignoring {len(extra_runs)} metadata rows not in the report: {sorted(extra_runs)}"
        )

    return (
        meta.filter(pl.col("run").is_in(report_runs))
        .select(METADATA_COLUMNS)
        .sort("injection_order")
    )


def attach_metadata(per_run: pl.DataFrame, meta: pl.DataFrame | None = None) -> pl.DataFrame:
    """Add sample sheet columns to a per-run table."""
    if meta is None:
        warnings.warn("no metadata given: using DIA-NN's run index as injection order")
        return per_run.with_columns(
            sample=pl.col("Run"),
            injection_order=pl.col("Run.Index") + 1,
            batch=pl.lit("unknown"),
            group=pl.lit("unknown"),
        ).sort("injection_order")

    return per_run.join(meta, left_on="Run", right_on="run", how="left").sort("injection_order")
