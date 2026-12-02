# 03_facs

Puts the analytical flow-cytometry readings of the single-copy insertion lines (measured on six days in three sets) on one
calibrated scale, and computes the bars of Figures 3A and 5B and the fold changes of Table S4. The calibration itself is in
`R/facs_calibration.R`.

| Script | What it does | Writes (`results/`) | Used for |
|---|---|---|---|
| `01_calibrate.R` | subtracts autofluorescence per day, puts the August 2024 and April 2026 sets on the December 2024 scale with a gain fitted on shared constructs; levels per clone and construct | `facs_readings.csv`, `facs_levels_clone.csv`, `facs_levels_construct.csv`, `facs_calibration.csv` | 3A, 5B, Table S4 |
| `02_figure_values.R` | the bars: each construct level relative to the panel's reference (inert insert in 3A, clone #7 in 5B), mean ± SD | `fig3a_facs.csv`, `fig5b_facs.csv` | 3A, 5B |
| `03_calibration_checks.R` | repeats the calibration under every plausible December autofluorescence (quoted in the S4 notes) | `facs_calibration_scenarios.csv`, `facs_af_scan.csv` | Table S4 |
| `04_fold_changes.R` | fold changes against clone #7, the inert insert and the core, with 95% intervals from 20,000 draws of the calibration errors (`SEED_FACS_MC`) | `facs_fold_changes.csv` | Table S4 |

Input: `data/facs_measurement_overview.xlsx`. Each script runs in seconds.

The December 2024 autofluorescence was taken from a control line (HyTK in place of the enhancer) because no untagged cells
were recorded on those days; `03_calibration_checks.R` shows how much the fold changes depend on that choice.
