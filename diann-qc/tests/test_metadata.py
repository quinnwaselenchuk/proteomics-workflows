"""Tests for the QC sample sheet: run-order guessing, reading and validation."""

import polars as pl
import pytest

from diann_qc.load import load_report
from diann_qc.metadata import (
    attach_metadata,
    guess_run_order,
    read_metadata,
    write_metadata_template,
)


def test_guess_run_order_handles_dates_numbers_and_reruns():
    # real Lumos naming: 6- and 8-digit dates, numbers that sort wrongly as text, a re-run
    runs = pl.DataFrame(
        {
            "Run": [
                "231026_LU4N_QWoz_2450_DIA_2uL_10",
                "20231115_LU4N_Qwoz_2450_DIA_2uL_17_new",
                "231026_LU4N_QWoz_2450_DIA_2uL_2",
                "231026_LU4N_Qwoz_2450_DIA_2uL_1",
            ],
            "Run.Index": [0, 1, 2, 3],
        }
    )
    ordered = guess_run_order(runs).sort("injection_order")["Run"].to_list()
    assert ordered == [
        "231026_LU4N_Qwoz_2450_DIA_2uL_1",
        "231026_LU4N_QWoz_2450_DIA_2uL_2",
        "231026_LU4N_QWoz_2450_DIA_2uL_10",
        "20231115_LU4N_Qwoz_2450_DIA_2uL_17_new",
    ]


def test_write_metadata_template_never_overwrites(report_path, tmp_path):
    out = tmp_path / "qc_metadata.csv"
    template = write_metadata_template(load_report(report_path), out)
    assert template.height == 2
    with pytest.raises(FileExistsError):
        write_metadata_template(load_report(report_path), out)


def test_read_metadata_handles_excel_semicolons_and_bom(tmp_path):
    path = tmp_path / "meta.csv"
    # what German Excel writes: BOM at the start, ";" as separator
    path.write_text(
        "﻿run;sample;injection_order;batch;group\nr2;S2;2;b1;A\nr1;S1;1;b1;A\n",
        encoding="utf-8",
    )
    meta = read_metadata(path, ["r1", "r2"])
    assert meta.columns == ["run", "sample", "injection_order", "batch", "group"]
    assert meta["run"].to_list() == ["r1", "r2"]  # sorted by injection order


def test_read_metadata_reports_all_problems_at_once(tmp_path):
    path = tmp_path / "meta.csv"
    path.write_text("run,sample,injection_order,batch,group\nr1,S1,1,b1,A\nr2,S2,1,b1,A\n")
    with pytest.raises(ValueError) as error:
        read_metadata(path, ["r1", "r2", "r3"])
    message = str(error.value)
    assert "duplicated injection_order" in message
    assert "r3" in message  # run missing from the sheet


def test_read_metadata_warns_about_extra_runs(tmp_path):
    path = tmp_path / "meta.csv"
    path.write_text("run,sample,injection_order,batch,group\nr1,S1,1,b1,A\nr9,S9,2,b1,A\n")
    with pytest.warns(UserWarning, match="r9"):
        meta = read_metadata(path, ["r1"])
    assert meta["run"].to_list() == ["r1"]


def test_attach_metadata_falls_back_to_run_index():
    per_run = pl.DataFrame({"Run": ["b", "a"], "Run.Index": [1, 0], "value": [2.0, 1.0]})
    with pytest.warns(UserWarning, match="run index"):
        result = attach_metadata(per_run, None)
    assert result["injection_order"].to_list() == [1, 2]
    assert result["Run"].to_list() == ["a", "b"]
