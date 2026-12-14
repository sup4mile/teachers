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

| Where to start | What to look for |
| --- | --- |
| [Calibration note](spatial_calibration.md) | Tables 1–4 cover inputs, estimates, targets and validation. See also the [comparison of experiments](spatial_calibration.md#additional-mechanisms). |
| [Baseline report](runs/exact-polish-base/report.txt) · [Fitted parameters](runs/exact-polish-base/theta.toml) | The saved fit, first-stage checks and identification diagnostics. An asterisk in the report marks a validation moment. |
| [Data guide](../../../data/spatial/README.md) · [First-stage estimates](../../../data/spatial/estimates/first_stage.md) | How district, occupation, ability and mobility data enter the calibration. |
| [Model writeup](../../../notes/spatial_teachers_model_eps0.md) · [Equilibrium solver](../spatial_continuous.jl) | The baseline model with zero parental cost share. |
| [Calibration log](calibration_log.md) · [Saved runs](runs/README.md) | Definitions, decisions, numerical checks and evidence by experiment. |
| [Running the calibration](slurm/README.md) | Julia entry points, batch jobs and sensitivity cases. |

To trace a result, start with [Table 3](spatial_calibration.md#table-3-internal-calibration).
The `default_targets()` function in [spatial_calibrate.jl](spatial_calibrate.jl)
lists each data value and whether it enters the fit. [spatial_moments.jl](spatial_moments.jl)
computes their model counterparts from the same equilibrium.
