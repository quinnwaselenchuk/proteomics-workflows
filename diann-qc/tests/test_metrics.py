"""Tests for the per-run QC metrics, using values built into the synthetic report."""

import pytest

from diann_qc.chromatography import chromatography_per_run, gradient_profile
from diann_qc.identifications import detection_counts, ids_per_run
from diann_qc.ion_mobility import ion_mobility_per_run
from diann_qc.load import load_report
from diann_qc.mass_accuracy import mass_accuracy_per_run
from diann_qc.sequence import sequence_per_run
from diann_qc.signal import signal_per_run


def by_run(df):
    """Rows in run order, so tests can index run 1 and run 2."""
    return df.sort("Run.Index")


def test_ids_per_run_applies_protein_group_filter(report_path):
    ids = by_run(ids_per_run(load_report(report_path)))
    assert ids["precursors"].to_list() == [4, 4]
    assert ids["peptides"].to_list() == [4, 4]
    assert ids["protein_groups"].to_list() == [2, 2]  # P3 fails the 1% PG q-value
    assert ids["proteotypic_share"].to_list() == [1.0, 1.0]


def test_detection_counts(report_path):
    counts = detection_counts(load_report(report_path), "precursors")
    assert counts.height == 4
    assert counts["n_runs"].to_list() == [2, 2, 2, 2]

    with pytest.raises(ValueError, match="level must be one of"):
        detection_counts(load_report(report_path), "proteins")


def test_chromatography_per_run(report_path):
    chrom = by_run(chromatography_per_run(load_report(report_path)))
    assert chrom["fwhm_median_s"].to_list() == pytest.approx([12.0, 12.0])
    assert chrom["rt_error_median"].to_list() == pytest.approx([0.05, 0.05], abs=1e-4)
    # run 2 elutes 0.1 min later: each run sits 0.05 min from the typical RT
    assert chrom["rt_shift_median"].to_list() == pytest.approx([-0.05, 0.05], abs=1e-4)


def test_gradient_profile_bins(report_path):
    profile = gradient_profile(load_report(report_path), bin_width=2.0)
    assert sorted(profile["rt_bin"].unique().to_list()) == [10.0, 20.0, 30.0, 40.0]
    assert profile["n_ids"].sum() == 8


def test_mass_accuracy_in_ppm(report_path):
    mass = by_run(mass_accuracy_per_run(load_report(report_path)))
    assert mass["ms1_ppm_median"].to_list() == pytest.approx([1.0, 1.0], rel=1e-3)
    assert mass["ms2_ppm_abs_median"].to_list() == pytest.approx([2.0, 2.0], rel=1e-3)


def test_signal_per_run(report_path):
    signal = by_run(signal_per_run(load_report(report_path)))
    assert signal["normalisation_factor"].to_list() == pytest.approx([1.0, 1.0])
    assert signal["ms1_total_signal"].to_list() == pytest.approx([1e9, 1e9])


def test_sequence_metrics(report_path):
    seq = by_run(sequence_per_run(load_report(report_path)))
    assert seq["mean_charge"].to_list() == pytest.approx([2.25, 2.25])
    # only PEPKTIDEK has a missed cleavage; AKPEPTIDER's K is followed by P
    assert seq["missed_cleavage_share"].to_list() == pytest.approx([0.25, 0.25])
    assert seq["median_length"].to_list() == pytest.approx([9.0, 9.0])
    # the single Met peptide is oxidised in run 1 only
    assert seq["met_oxidation_share"].to_list() == pytest.approx([1.0, 0.0])


def test_ion_mobility(report_path, pasef_report_path):
    im = ion_mobility_per_run(load_report(pasef_report_path))
    assert im["im_error_median"].to_list() == pytest.approx([0.01, 0.01], abs=1e-4)

    with pytest.raises(ValueError, match="no ion-mobility values"):
        ion_mobility_per_run(load_report(report_path))
