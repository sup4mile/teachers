# Spatial calibration

The calibration asks whether the model can explain the suburban earnings advantage
and the distribution of teachers across schools. In the baseline, we measure spatial gaps as suburb
minus city within the same commuting zone.

For the first calibration from September 29, 2026 (baseline), we first estimate occupational choice and
ability using ACS and NLSY data. We then fit eight parameters jointly in equilibrium.
The model matches all eight targets, including teaching shares, the salary and
enrollment gaps, and the city–suburb move rate.

The [untargeted outcomes](spatial_calibration.md#table-4-untargeted-validation) show where
the model falls short. It predicts slightly lower suburban earnings and more teachers
per pupil in the suburbs. Both gaps go the other way in the data. The predicted test
score gap is about one fifth of the observed gap.

Later experiments tested commuting, housing, fertility, salary schedules, licensure,
peer effects, class size and teacher assignment. Paying teachers for additional
schooling brings their education and pay closer to the data. Household sorting
remains unresolved. **All extensions remain experimental.**

## Contents

**Notes**

| File | What it covers |
| --- | --- |
| [spatial_calibration.md](spatial_calibration.md) | The calibration note. Tables 1–4 cover inputs, estimates, targets and validation. See also the [comparison of experiments](spatial_calibration.md#additional-mechanisms). |
| [calibration_log.md](calibration_log.md) | Definitions, derivations, decisions, numerical checks and run history by experiment. |
| [spatial_housing_plan.md](spatial_housing_plan.md) | Plan for adding housing markets, since built in [housing/](../housing/README.md). |

**Code**

| File | What it does |
| --- | --- |
| [spatial_first_stage.jl](spatial_first_stage.jl) | Estimates occupations and ability outside the equilibrium. |
| [spatial_calibrate.jl](spatial_calibrate.jl) | The calibration library: parameters, bounds, targets (`default_targets()`) and the criterion. |
| [spatial_moments.jl](spatial_moments.jl) | Model counterparts of the targeted and validation moments. |
| [spatial_screen.jl](spatial_screen.jl) · [screen_plots.py](screen_plots.py) | Sobol screen of the moments over the parameter bounds, with plots. |
| [spatial_estimate.jl](spatial_estimate.jl) | Multistart (TikTak) search for the fit. |
| [spatial_diagnose.jl](spatial_diagnose.jl) | Report at a given parameter vector: moments, refinement, Jacobian and first-stage consistency. |
| [spatial_counterfactual.jl](spatial_counterfactual.jl) | Validation outcomes with teacher composition held fixed. |
| [spatial_supply_audit.jl](spatial_supply_audit.jl) | Decomposition of the teacher-supply elasticity under commuting. |
| [spatial_uncertainty.jl](spatial_uncertainty.jl) | Delta-method uncertainty for the validation moments. |
| [spatial_cli.jl](spatial_cli.jl) | Command-line options shared by the estimation and diagnostic scripts. |
| [spatial_reference.toml](spatial_reference.toml) | Frozen consumption and human-capital units. Keep fixed across comparisons. |
| [estimation/](estimation/Project.toml) | Julia environment for the scripts above (`Project.toml`, `Manifest.toml`). |

**Running jobs:** [slurm/](slurm/README.md)

| File | What it does |
| --- | --- |
| [slurm/README.md](slurm/README.md) | How to check the baseline, run a new search and run sensitivity panels. |
| [screen.sh](slurm/screen.sh) · [estimate.sh](slurm/estimate.sh) · [diagnose.sh](slurm/diagnose.sh) | Batch scripts for the screen, the search and the diagnostics. |
| [panel.sh](slurm/panel.sh) · `cases_*.tsv` | Job array over a list of cases, one list per experiment round. |
| [reeval_code.sh](slurm/reeval_code.sh) | Re-evaluates a fit on a saved code snapshot. |
| [panel_summary.py](slurm/panel_summary.py) · [experiments_summary.py](slurm/experiments_summary.py) | Tables comparing moments across cases. |

**Saved results:** [runs/](runs/README.md)

| Path | What it holds |
| --- | --- |
| [runs/README.md](runs/README.md) | Index of saved evidence by question, and what stays local. |
| [exact-polish-base/](runs/exact-polish-base/) | The baseline: [report.txt](runs/exact-polish-base/report.txt) (fit, first-stage checks and identification diagnostics; an asterisk marks a validation moment) and [theta.toml](runs/exact-polish-base/theta.toml) (fitted parameters). |
| `exact-grid-*/` · [exact-ms/](runs/exact-ms/) | Finer-grid checks and 15 multistart fits at the baseline. |
| `screen/` · `panel/` · `polish-noincome/` | Sobol screen, and the earlier nine-target fit with its sensitivity panel. |
| [factorial-20261019/](runs/factorial-20261019/scores.md) · [peer-20261025/](runs/peer-20261025/refit_scores.md) | Combinations of mechanisms and peer effects. |
| [ccs-20261026/](runs/ccs-20261026/refit_table.md) · [ccs-simple-20261101/](runs/ccs-simple-20261101/compare_table.md) · [ccs-mech-20261102/](runs/ccs-mech-20261102/RESULTS.md) | Constant class size. |
| [pam-20261118/](runs/pam-20261118/RESULTS.md) | Rank matching of students and teachers. |
| [housing-ek-20261210/](runs/housing-ek-20261210/RESULTS.md) | Housing markets. |

**Elsewhere in the repository**

| Path | What it holds |
| --- | --- |
| [spatial_continuous.jl](../spatial_continuous.jl) · [spatial_continuous_script.jl](../spatial_continuous_script.jl) | The equilibrium solver and its standalone runner. |
| [assignment/](../assignment/README.md) · [housing/](../housing/README.md) | Teacher–student assignment and housing-market extensions. |
| [notes/spatial_teachers_model_eps0.md](../../../notes/spatial_teachers_model_eps0.md) | Model writeup for the baseline with zero parental cost share. |
| [data/spatial/README.md](../../../data/spatial/README.md) · [first_stage.md](../../../data/spatial/estimates/first_stage.md) | How district, occupation, ability and mobility data enter the calibration. |

To trace a result, start with [Table 3](spatial_calibration.md#table-3-internal-calibration).
The `default_targets()` function in [spatial_calibrate.jl](spatial_calibrate.jl)
lists each data value and whether it enters the fit. [spatial_moments.jl](spatial_moments.jl)
computes their model counterparts from the same equilibrium.
