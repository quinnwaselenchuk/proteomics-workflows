"""Shared test fixtures: a tiny synthetic DIA-NN report with known values."""

import matplotlib

matplotlib.use("Agg")  # draw plots without a screen (needed on CI servers)

import polars as pl
import pytest

RUNS = ["231026_LU_test_1", "231026_LU_test_2"]

# 4 target precursors per run; values chosen so every metric has a known answer
PRECURSORS = [
    # sequence,    protein, PG q-value, charge
    ("PEPTIDEK", "P1", 0.001, 2),
    ("AKPEPTIDER", "P1", 0.001, 2),  # K before P: not a missed cleavage
    ("MPEPTIDEK", "P2", 0.001, 2),  # Met: oxidised in run 1 only
    ("PEPKTIDEK", "P3", 0.05, 3),  # 1 missed cleavage; protein fails the 1% PG filter
]


def make_report(with_ion_mobility: bool = False) -> pl.DataFrame:
    rows = []
    for run_index, run in enumerate(RUNS):
        rt_offset = 0.1 * run_index  # run 2 elutes 0.1 min later
        for i, (seq, protein, pg_q, charge) in enumerate(PRECURSORS):
            oxidised = seq.startswith("M") and run_index == 0
            rt = 10.0 + 10 * i + rt_offset
            rows.append(
                {
                    "Run": run,
                    "Run.Index": run_index,
                    "Precursor.Id": f"{seq}{charge}",
                    "Stripped.Sequence": seq,
                    "Modified.Sequence": f"M(UniMod:35){seq[1:]}" if oxidised else seq,
                    "Precursor.Charge": charge,
                    "Precursor.Mz": 500.0,
                    "Protein.Group": protein,
                    "Proteotypic": 1,
                    "RT": rt,
                    "Predicted.RT": rt - 0.05,
                    "RT.Start": rt - 0.1,
                    "RT.Stop": rt + 0.1,
                    "FWHM": 0.2,  # minutes -> 12 s
                    "IM": 0.9 if with_ion_mobility else 0.0,
                    "Predicted.IM": 0.89 if with_ion_mobility else 0.0,
                    "Precursor.Quantity": 1000.0 * (i + 1),
                    "Ms1.Apex.Mz.Delta": 0.0005,  # 0.0005 / 500 -> 1 ppm
                    "Best.Fr.Mz.Delta": 0.002,  # 0.002 / 1000 -> 2 ppm
                    "Best.Fr.Mz": 1000.0,
                    "Normalisation.Factor": 1.0,
                    "Ms1.Total.Signal.Before": 1e9,
                    "Ms1.Profile.Corr": 0.9,
                    "Q.Value": 0.001,
                    "PG.Q.Value": pg_q,
                    "Decoy": 0,
                }
            )
        # rows that load_report() must remove: a decoy and a low-confidence precursor
        rows.append({**rows[-1], "Precursor.Id": "DECOYK2", "Decoy": 1})
        rows.append({**rows[-2], "Precursor.Id": "LOWQK2", "Q.Value": 0.5})
    return pl.DataFrame(rows)


@pytest.fixture
def report_path(tmp_path):
    """Orbitrap-like report (no ion mobility) written to a temporary parquet file."""
    path = tmp_path / "report.parquet"
    make_report().write_parquet(path)
    return path


@pytest.fixture
def pasef_report_path(tmp_path):
    """timsTOF-like report (with ion mobility)."""
    path = tmp_path / "report_pasef.parquet"
    make_report(with_ion_mobility=True).write_parquet(path)
    return path
