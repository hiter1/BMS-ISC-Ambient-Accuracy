# Ambient-temperature accuracy for battery fault separation

This repository provides code and saved analysis files for **Ambient-Temperature Accuracy Requirements for Distinguishing Internal Short Circuits From Current-Sensor Offsets in Single Battery Cells**.

The study examines how to distinguish an internal short circuit (ISC) from a current-sensor offset in a single cell. It uses electrical and thermal information. The analysis considers bounded ambient uncertainty and correlated residuals.

## Start here

| Review task | Entry point |
| --- | --- |
| Read the methods and data description | [Methods and data](docs/METHODS_AND_DATA.md) |
| View the three paper figures | [figures/](figures/) and [plotting data](data/plotting/) |
| Read the model and test code | [src/](src/) |
| Reproduce counts, intervals, boundaries and budgets | `python -B scripts/reproduce.py` |
| View the saved reference results | [data/reference_results/](data/reference_results/) |
| Check file hashes | `python -B scripts/check_release.py` |

## Quick reproduction

Use Python 3.12. Dependencies are listed in [requirements.txt](requirements.txt).

```bash
python3.12 -m venv .venv
# macOS/Linux
source .venv/bin/activate
# Windows PowerShell instead: .\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -B scripts/check_release.py
python -B -m unittest discover -s tests -p 'check_*.py'
python -B scripts/reproduce.py
```

Run these commands from the repository root. Results are saved in `outputs/reproduction/`. Git ignores this directory. For another run, choose a new directory with `--output outputs/another_run`. Existing output directories are not overwritten.

The command reproduces the tables and plotting data from saved analysis files. It also checks the design rule using its own threshold. The rebuilt counts, intervals and boundaries are compared with the reference results. The check is saved in `verification.json`.

Raw-data processing and fault injection are not rerun. The model, residual, covariance and GLR functions are included in `src/`. The full workflow from raw MAT files is not included.

## Main result checks

The following results use 30-minute windows, a 100-ohm ISC and an ambient uncertainty half-width of 0.35 degrees Celsius.

| Method/background | Paired ISC identifications |
| --- | ---: |
| Thermal test, original background | 19/22 |
| Thermal test, added ambient drop | 10/22 |
| Electrical test, either background | 1/22 |

The design rule is checked separately at a thermal-test threshold of about 11.9193. Each window uses the weakest tested ISC accepted by the rule. The identification counts are 118/127, 119/127 and 118/127 for uncertainty half-widths of 0.20, 0.35 and 0.50 degrees Celsius, respectively. This threshold differs from those used for the nominal 1% false-alarm comparison.

## Optional calibration replay

```bash
python -B scripts/recalibrate.py --output outputs/calibration_replay
```

This command repeats the Gaussian threshold calibration from saved healthy projection matrices. The null hypothesis uses the positive ambient endpoint. It uses the original seed and 262144 samples for each null configuration. An upper tolerance order statistic accounts for Monte Carlo quantile uncertainty.

The command saves calibration CSV files. The saved inputs remain unchanged. This step can take longer than the table and plotting-data reproduction. Results may differ slightly across library versions and numerical solvers. This command does not rebuild the projection matrices from raw MAT files. It is separate from quick reproduction.

## Data and interpretation

The healthy Panasonic 18650PF measurements come from [Mendeley Data, version 1](https://doi.org/10.17632/wykht8y7tg.1). Raw MAT files and measurement time series are not included. The CSV files contain fault scores, calibration statistics and analysis results. The NPZ files contain residual autocovariances or healthy projection matrices.

Simulated fault responses are added to measured healthy backgrounds. Prediction and fault injection use the same underlying model. The analysis uses known fault onsets and reference initial states. All windows come from one cell. They are not independent cell replicates.

The nominal 1% false-alarm target assumes the adopted Gaussian model. Physical ISC tests, tests on other cells and the full online detection and isolation process remain for future work.

## Provenance and reuse

[PROVENANCE.json](PROVENANCE.json) lists the source snapshot and hashes of copied research files. [MANIFEST.json](MANIFEST.json) lists hashes for this release. The scientific inputs are copied without changes. The review scripts use the new file paths and omit historical reports. Figure PDFs are copied from the manuscript. The rebuilt plotting data are checked against the saved data.

No third-party packages are bundled. Their own licenses apply. No open-source license is granted for this repository at this stage; public availability does not itself grant unrestricted reuse rights. Record the repository commit when referring to these artifacts.
