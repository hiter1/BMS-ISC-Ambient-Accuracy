# Ambient-temperature accuracy for battery fault separation

Companion code and frozen analysis artifacts for **Ambient-Temperature Accuracy Requirements for Distinguishing Internal Short Circuits From Current-Sensor Offsets in Single Battery Cells**.

The study examines a single-cell monitoring problem: distinguishing an internal short circuit (ISC) from a current-sensor offset using electrical and thermal information, with bounded ambient uncertainty and correlated residuals.

## Start here

| Review task | Entry point |
| --- | --- |
| Understand scope and reproduction stages | [Methods and data](docs/METHODS_AND_DATA.md) |
| Check the three paper figures | [figures/](figures/) and [plotting data](data/plotting/) |
| Inspect the numerical/structural implementation | [src/](src/) |
| Reproduce counts, intervals, boundaries and budgets | `python -B scripts/reproduce.py` |
| Inspect the frozen reference tables | [data/reference_results/](data/reference_results/) |
| Verify downloaded file bytes without scientific packages | `python -B scripts/check_release.py` |

## Quick reproduction

Use Python 3.12. Dependencies are recorded in [requirements.txt](requirements.txt).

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

Run commands from the repository root. Generated files go to `outputs/reproduction/`, which is ignored by Git. The script refuses to overwrite an existing output directory; use `--output outputs/another_run` for another run.

The reproduction command recomputes paired ISC counts, binomial reference intervals, healthy and current-offset false indications, empirical 50% resistance boundaries, conditional GLR boundaries, engineering-budget summaries, Table I, constant-voltage Table II budgets, Figure 2 and Figure 3 plotting data, and the separate rule-threshold check. It compares rebuilt aggregates and plotting data with the frozen reference values and writes `verification.json`.

This is a **saved-score reproduction**. Evaluation scores, design sensitivities and healthy projection matrices are frozen inputs. The command does not fit the original model, regenerate raw measurement residuals, or rerun fault injections. The public release contains the model, residual, covariance and GLR implementations, but does not package the original end-to-end raw-MAT experiment orchestration. Raw-data reproduction is therefore not a one-command capability of this release.

## Main result checks

At an ambient uncertainty half-width of 0.35 degrees Celsius, 30-minute windows and a 100-ohm ISC:

| Method/background | Paired ISC identifications |
| --- | ---: |
| Thermal test, original background | 19/22 |
| Thermal test, added ambient drop | 10/22 |
| Electrical test, either background | 1/22 |

At the separate rule-test threshold of approximately 11.9193, the weakest tested ISC accepted by the design rule is identified in 118/127, 119/127 and 118/127 windows for uncertainty half-widths of 0.20, 0.35 and 0.50 degrees Celsius, respectively. These counts use a different threshold from the nominal 1% calibrated comparison.

## Optional calibration replay

```bash
python -B scripts/recalibrate.py --output outputs/calibration_replay
```

This replays the endpoint Gaussian Monte Carlo calibration from **saved healthy projection matrices**, using the original seed, 262144 samples per null configuration and the upper tolerance order-statistic rule. It writes calibration CSVs without changing frozen inputs. Depending on the machine, it may take substantially longer than aggregate reproduction. Floating-point eigensolvers and library versions can cause small cross-platform differences. This stage does not reconstruct the projection matrices from raw MAT files and is not part of the quick reproduction check.

## Data and interpretation

The measurements are healthy Panasonic 18650PF records from [Mendeley Data, version 1](https://doi.org/10.17632/wykht8y7tg.1). Raw MAT files and row-level measurement time series are not redistributed here. The included CSVs contain model-derived fault scores, calibration statistics and analysis results; NPZ files contain residual autocovariances or reduced healthy projection matrices.

Fault responses are model-generated increments added to measured healthy backgrounds. Prediction and injection share the underlying model. Conditions include known fault onset, reference initialization and a single cell; windows are not independent cell replicates. The nominal 1% calibration target is conditional on the adopted Gaussian model. Real ISC experiments, cross-cell generalization and end-to-end online isolation were not validated.

## Provenance and reuse

[PROVENANCE.json](PROVENANCE.json) records the source snapshot and SHA-256 hashes of copied research artifacts. [MANIFEST.json](MANIFEST.json) covers the public release. The scientific inputs are retained byte-for-byte; the review scripts adapt file paths and omit historical reporting. Figure PDFs are copies of the manuscript illustrations, and generated plotting data are checked numerically.

No third-party packages are bundled. Their own licenses apply. No open-source license is granted for this repository at this stage; public availability does not itself grant unrestricted reuse rights. Record the repository commit when referring to these artifacts.
