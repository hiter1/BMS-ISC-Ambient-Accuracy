# Methods, data and paper mapping

## Implementation

| Method | Implementation |
| --- | --- |
| Numerical second-order RC and lumped thermal model | `src/model.py::simulate` |
| Linearized signatures and Bartlett-tapered colored covariance | `src/distinguishability.py` |
| Voltage-driven MSO1 temperature residual and bounded-ambient thermal GLR | `src/diagnoser.py` |
| Composite voltage GLR and ambient-accuracy inversion | `src/design_baseline.py` |
| Symbolic battery model and ambient-condition variants | `src/structural_model.py`, `src/structural_variants.py` |
| Design relation, intervals and nonoverlapping-window helpers | `src/revision_validation.py` |

The core method files are copied without changes. Some helper functions keep their original names. Some provide optional checks. Use the commands listed in the README to run this release.

## Paper mapping

| Paper element | Saved inputs | Output |
| --- | --- | --- |
| Figure 1 | `figures/Fig1_circuit.pdf`; numerical model equations | The circuit diagram is included as a PDF |
| Table I | Symbolic model and five ambient/measurement variants | `TableI_selected_MSO_signatures.csv`, `structural_conditions.csv` |
| Figure 2 | `data/design/prior_kl_boundaries.csv`, `data/model/25C.json` | `Fig2_design_chart_origin.csv` |
| Table II | Shape resolutions at each temperature and fixed heat-transfer coefficients | `TableII_constant_voltage_budgets.csv`; infeasible budgets are left blank |
| Figure 3 | Thermal and electrical scores and conditional GLR boundaries | Three `Fig3_*min_counts_and_CI.csv` files and `Fig3_boundary_plot.csv` |
| Table III | `data/evaluation/scores.csv`, `voltage_scores.csv` | `performance.csv`, `healthy_false_isc.csv`, `bias_false_isc.csv` |
| Separate design-rule check | Worst-case design boundary and saved fault and healthy scores under the added ambient drop | `rule_threshold_check.csv` |

MSO1 and MSO2 in Table I identify the selected fault signatures in the paper. The library may list the MSOs in a different order. The script also exports all electrothermal MSO signatures.

## Input files

| Directory | Contents |
| --- | --- |
| `data/evaluation/` | Saved scores and nuisance estimates for each window. The `valid` column keeps the original model-support and calibration checks. |
| `data/calibration/` | Healthy window metadata, projection matrices, thresholds and group settings. Source paths refer to the public dataset. Raw measurements are not included. |
| `data/model/` | Fixed model-v1 parameters and OCV tables for 0, 10 and 25 degrees Celsius. The JSON files retain the original source paths. The OCV tables are stored in this directory. |
| `data/noise/` | Cycle 3 autocovariances for the colored-covariance calculation. |
| `data/design/` | Saved window sensitivities, shape resolutions and KL boundaries. |
| `data/reference_results/` | Saved summary results and Gaussian false-alarm checks. The reproduction script compares its outputs with the listed reference files. It does not rerun the independent Gaussian grid check. |
| `data/plotting/` | Plotting data for the current paper. Figure numbers follow the manuscript. |

## Reproduction steps

1. **Check the files.** Run `scripts/check_release.py` to verify SHA-256 hashes. This requires only the Python standard library.
2. **Reproduce the paper summaries.** Run the method tests and `scripts/reproduce.py`. These commands check the structural and numerical methods and rebuild the tables and plotting data from saved analysis files.
3. **Repeat the calibration if needed.** Run `scripts/recalibrate.py`. It computes Monte Carlo thresholds from saved healthy projection matrices.

The full raw-data workflow is not included. These commands do not refit the model, rebuild projection matrices from measurements or rerun fault injections.

The raw dataset is available at https://doi.org/10.17632/wykht8y7tg.1. Check the provider's metadata and license before reusing or sharing it. Dataset archives can have different directory structures. The file, window and initial state must all match the experiment settings.

## Statistical definitions

A paired ISC identification requires an ISC indication in the fault window and none in its matched healthy window. Each healthy window is counted once. It is not counted again for each resistance.

The stress case adds a negative ambient thermal response. The electrical record remains unchanged. The electrical test therefore uses the same scores in both cases.

The engineering criterion uses D*=11.205305, alpha=1/3600 and a target power of 90%. The calibrated GLR boundaries use sqrt(c)/norm(s_a). The separate design-rule check uses a thermal-test threshold of 11.9193. These criteria are reported separately.

Binomial intervals describe uncertainty in the observed counts. Windows from the same cell can still be dependent.
