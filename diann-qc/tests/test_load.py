"""Tests for loading DIA-NN reports."""

import polars as pl
import pytest

from diann_qc.load import has_ion_mobility, load_report


def test_load_report_removes_decoys_and_low_confidence(report_path):
    df = load_report(report_path).collect()
    assert df.height == 8  # 2 runs x 4 target precursors
    assert "DECOYK2" not in df["Precursor.Id"].to_list()
    assert "LOWQK2" not in df["Precursor.Id"].to_list()


def test_load_report_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        load_report(tmp_path / "does_not_exist.parquet")


def test_load_report_missing_columns(tmp_path):
    path = tmp_path / "incomplete.parquet"
    pl.DataFrame({"Run": ["a"], "Q.Value": [0.001]}).write_parquet(path)
    with pytest.raises(ValueError, match="missing expected columns"):
        load_report(path)


def test_has_ion_mobility(report_path, pasef_report_path):
    assert has_ion_mobility(load_report(report_path)) is False
    assert has_ion_mobility(load_report(pasef_report_path)) is True
