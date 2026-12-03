# diann-qc

[![diann-qc](https://github.com/quinnwaselenchuk/proteomics-workflows/actions/workflows/diann-qc.yml/badge.svg)](https://github.com/quinnwaselenchuk/proteomics-workflows/actions/workflows/diann-qc.yml)

Instrument-focused quality control for [DIA-NN](https://github.com/vdemichev/DiaNN) 2.x reports.

`diann-qc` summarises instrument performance metrics acorss runs. Every per-run metric is plotted against injection order, so drift, batch effects and failing runs can easily be flagged.

## What it checks

- **Identifications:** precursors, peptides and protein groups per run; proteotypic share
- **Completeness:** how many features are identified in how many runs
- **Chromatography:** RT shift vs. other runs, RT prediction error, median FWHM, effective gradient end
- **Gradient heatmaps:** IDs, FWHM and RT shift per run along the gradient
- **Mass accuracy:** MS1 and MS2 error in ppm (signed and absolute medians)
- **Signal:** total MS1 signal, DIA-NN normalisation factor, median precursor intensity, MS1 profile correlation
- **Sequence:** mean charge, missed cleavages (trypsin), peptide length, Met oxidation
- **Ion mobility:** measured vs. predicted 1/K0 (timsTOF only, added automatically)

## Installation

Requires [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/quinnwaselenchuk/proteomics-workflows.git
cd proteomics-workflows/diann-qc
uv sync
uv run diann-qc --help
```

## Usage

1. **(Optional) Create a sample sheet.** This writes `QC_metrics/qc_metadata.csv` next to the report, with injection order guessed from the run names:

   ```bash
   uv run diann-qc init-metadata path/to/report.parquet
   ```

   Open it in Excel, check `injection_order`, fill in `sample` (and optionally `group`), and save as CSV. Comma- and semicolon-separated files are both accepted. The columns are:

   - `run`: run name exactly as in the DIA-NN report
   - `sample`: short label, e.g. to match runs across instruments
   - `injection_order`: acquisition order (1, 2, 3, ...)
   - `batch`: e.g. acquisition date; pre-filled from the run name when possible
   - `group`: optional free label, e.g. sample type

2. **Run the QC:**

   ```bash
   uv run diann-qc run path/to/report.parquet -m path/to/qc_metadata.csv --title "My instrument"
   ```

   Options:

   - `-o`, `--output-dir`: output folder (default: `QC_metrics` next to the report)
   - `--color-by`: `batch` (default), `group` or `none`
   - `--title`: title prefix for the plots (default: report file name)

   Without a sample sheet, DIA-NN's run index is used as the injection order.

## Outputs

Written to `QC_metrics/`:

- `<report>_qc_plots.pdf`: all plots, one section per page
- `<report>_qc_metrics.csv`: every per-run metric in one table

## From Python

```python
from diann_qc.report import run_qc

metrics = run_qc("report.parquet", metadata_path="qc_metadata.csv", color_by="group")
```

Individual modules (`diann_qc.identifications`, `diann_qc.chromatography`, ...) can also be used on their own, e.g. in a notebook. Plot functions accept `ylims` (per-run plots) or `vlim` (heatmaps) to put several datasets on the same scale.

## Notes

- Input: DIA-NN 2.x `report.parquet`. Precursors are filtered at 1% q-value; protein groups additionally at 1% PG q-value.
- Missed cleavages assume trypsin.
- Developed and tested on DIA-NN 2.3 reports from an Orbitrap Fusion Lumos and a timsTOF HT (Kaulich et al., 2025, *Nature Communications*).