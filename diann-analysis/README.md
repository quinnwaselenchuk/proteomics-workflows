# diann-analysis

Standard analysis script for DIA-NN 2.x reports, from precursors to differential expression. A starting point for routine bottom-up proteomics projects: copy the script, edit the settings, run it section by section.

## What it does

1. Rolls up precursors to proteins with MaxLFQ (DIA-NN R package), after q-value filtering and contaminant removal
2. Filters proteins by presence per group
3. Normalises with VSN and/or median normalisation
4. Produces QC plots: quantified proteins, intensity distributions, VSN mean-SD, CVs, PCA, sample correlation
5. Optionally imputes missing values (downshifted normal, Perseus-style)
6. Tests contrasts with limma, with optional covariates and blocking (fixed or random effect)
7. Draws volcano plots and writes the results

## Requirements

- R (>= 4.1) and RStudio
- Package versions are pinned with renv: open `diann-analysis.Rproj` and run `renv::restore()` once

## Usage

1. Copy `diann_analysis.R` into your project folder
2. Edit the Settings section at the top: at least `report_file`, `metadata_file` and `contrasts`
3. Run it section by section in RStudio (Code > Show Document Outline; Cmd + Option + T runs the current section)
4. If `metadata_file` doesn't exist yet, the script writes a template and stops. Fill it in, then run again

## Metadata

One row per run:

- `sample_id`: run name exactly as in the DIA-NN report
- `label`: short, unique sample name used in plots and outputs
- `group`: experimental group; must start with a letter, with no spaces or hyphens
- `exclude`: `TRUE` leaves a run out entirely, including the MaxLFQ roll-up; empty or `FALSE` keeps it
- any other columns (e.g. `replicate`, `batch`) can be used as `block` or `covariates`

CSV files saved from Excel with commas or semicolons are both read.

## Naming runs

If run names follow a fixed pattern, the metadata template fills itself in. Recommended:

`date_instrument_operator_project_group_replicate_injection`, e.g. `20231026_LU4N_QW_2450_CA1_M1_001`

1. Fields are separated by underscores, in a fixed order
2. No underscores inside a field; use hyphens instead (`CA1-P3`, not `CA1_P3`)
3. Date as `YYYYMMDD`: the acquisition date, also used as batch
4. Injection number zero-padded (`001`, `002`, ...) and counting through the whole sequence, so it gives the run order
5. Replicate names the biological unit (e.g. `M1` for mouse 1), so it can be used directly as a block
6. Re-runs keep the same name except for date and injection number: no suffixes like `_new`
7. Only letters, numbers and hyphens: no spaces, dots or special characters
8. Fields the instrument adds at the end (e.g. the timsTOF's `_Slot2-5_1_144`) are fine and will be ignored

The `run_name_fields` setting tells the script how to read the names. If you used a different pattern, change it, or set it to `character(0)` and fill in the template by hand.

## Outputs

Written to `analysis_results/` next to the report (configurable):

- `protein_intensities.csv`: filtered, normalised log2 protein intensities
- `protein_intensities_imputed.csv`: the same with imputed values (only if imputation is on)
- `de_results.csv`: all contrasts, with log2 fold change, p-values, BH-adjusted p-values (per contrast), regulation, and observed/imputed values per group
- `analysis_plots.pdf`: all plots (if `generate_pdf <- TRUE`, otherwise they print in RStudio)
- `protein_intensities_raw.csv`: cached MaxLFQ output, reused as long as the included runs stay the same
- `session_info.txt`: R and package versions used

## Notes

- After changing the identification filters, set `use_cached_proteins <- FALSE` once to redo the roll-up
- A `local_settings.R` next to the script overrides any setting and is useful for testing without editing the script