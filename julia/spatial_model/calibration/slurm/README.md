# Running the spatial calibration

For the existing results, see the [baseline report](../runs/exact-polish-base/report.txt)
and [experiment index](../runs/README.md). These instructions are for new runs.

## Which code runs each step?

| Task | Entry point | SLURM script |
| --- | --- | --- |
| Estimate occupations and ability outside equilibrium | [spatial_first_stage.jl](../spatial_first_stage.jl) · [inputs and outputs](../../../../data/spatial/README.md#first-stage-estimation--spatial_first_stagejl-t2b) | Short serial first stage |
| Explore the parameter bounds | [spatial_screen.jl](../spatial_screen.jl) · [screen_plots.py](../screen_plots.py) | [screen.sh](screen.sh) |
| Search from multiple starts | [spatial_estimate.jl](../spatial_estimate.jl) · [TikTak](../../../TikTak.jl/README.md) | [estimate.sh](estimate.sh) |
| Evaluate, refine or check a fit | [spatial_diagnose.jl](../spatial_diagnose.jl) | [diagnose.sh](diagnose.sh) for diagnostics or [panel.sh](panel.sh) for an array of cases |
| Evaluate once on a specific code snapshot | [spatial_diagnose.jl](../spatial_diagnose.jl) | [reeval_code.sh](reeval_code.sh) with `CODE` set to the snapshot root |

The separate [model runner](../../spatial_continuous_script.jl) tests the solver and
produces figures. Its default `Params()` differs from the fitted September baseline.

The calibration scripts use the [estimation environment](../estimation/Project.toml) and its local
TikTak dependency. [spatial_cli.jl](../spatial_cli.jl) handles shared options.
[spatial_reference.toml](../spatial_reference.toml) fixes consumption and human capital
units. The fitted parameters are in [theta.toml](../runs/exact-polish-base/theta.toml).
Keep the reference fixed for comparisons. The estimator's `--calibrate-phi` reports
the schooling calibration and `--freeze-reference` writes reference levels. Both
are for deliberate changes to the reference configuration.

## Check the baseline on Linstat

Submit from the repository root. Use SLURM for any parallel workload or one that
could exceed 20 minutes. Refresh ResearchDrive credentials before submission.
The examples use a fresh output directory and put scheduler logs in your home directory.

```bash
rdmount
cal=julia/spatial_model/calibration
base="$cal/runs/exact-polish-base"
logs="$HOME/slurm_logs"
mkdir -p "$logs"
run=$(mktemp -d "$cal/runs/check-XXXXXXXX") || exit 1
echo "$run"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sbatch --output="$logs/%x-%j.out" "$cal/slurm/diagnose.sh" \
    --theta "$base" --consistency --jacobian --out "$run/baseline"
```

This re-solves at the saved parameters. `--consistency` checks the first stage in
equilibrium and `--jacobian` checks local identification. Add `--grid Nz=9` for a
finer ability grid. Add `--polish` only if you want to refit. Inspect `report.txt`,
`theta.toml` and `moments.toml` under the new output path.

Record the job ID, command, configuration and output directory. Check the job state,
exit code and log before interpreting the report. Confirm that the report contains
the requested Jacobian, since the diagnostic can finish even if that check fails.
The search and diagnostic scripts derive the worker count from the CPU allocation.
Keep the code fixed while jobs are pending or running.

## Search and refine a new fit

After the setup above, use a fresh run path for each new search.
The search writes a journal. Resuming with `--resume` requires the same problem ID,
which depends on the model source. The first local search runs on one worker.

```bash
sbatch -c 48 --output="$logs/%x-%j.out" "$cal/slurm/estimate.sh" \
    --run-dir "$run/search" --n-samples 470 --n-local 47 \
    --local-max-evals 150 --max-evals 8000
```

Once the search has completed successfully, refine its best point.

```bash
sbatch --output="$logs/%x-%j.out" "$cal/slurm/diagnose.sh" \
    --theta "$run/search" --polish --jacobian --consistency --out "$run/polish"
```

Repeat any changes to the problem in both jobs, including `--fix`, `--external`,
`--measure`, `--target`, `--target-se`, `--activate` and `--deactivate`.
`--theta` selects a starting point. It does not restore the experiment's options.

## Sensitivity panels

For the focused sensitivity cases at the **eight-target baseline**, use the variables
from the setup above. Set both paths explicitly. The defaults point to the historical
Table 5 case list and its saved output directory.

```bash
cases="$cal/slurm/cases_exact_panel.tsv"
n=$(grep -vc '^#' "$cases")
PANEL_CASES="$cases" PANEL_OUT="$run/panel" \
    sbatch --array="1-$n%8" --output="$logs/%x-%A_%a.out" "$cal/slurm/panel.sh" "$base"
```

Each non-comment row supplies a case name and tab-separated argument string.
`panel.sh` refits by default. Set `PANEL_MAX_ITER=0` for fixed-parameter evaluations.
Check the header and starting paths before reusing older lists. Some cases specify
their own `--theta` or require local run directories, frozen code or a separate driver.

| Case lists | Purpose |
| --- | --- |
| [cases_exact_panel.tsv](cases_exact_panel.tsv) | Class-size curvature, exposure, location tastes and willingness to pay at the exact baseline. |
| [panel_cases.tsv](panel_cases.tsv) | [Original Table 5](../../../../data/spatial/estimates/sensitivity_panel.md) included staffing as a ninth target. Reproducing the old specification requires restoring its target settings. [panel_summary.py](panel_summary.py) reads the historical panel. |
| `cases_revenue`, `cases_tradeoffs`, `cases_teacher`, `cases_sorting`, `cases_housing`, `cases_combined`, `cases_round3`, `cases_holdout`, `cases_final` | October experiments and re-evaluations. [experiments_summary.py](experiments_summary.py) compares the resulting moments. |
| `cases_ccs_*.tsv` · `cases_pam_*.tsv` | Constant class size and within-location assignment. See the [assignment notes](../../assignment/README.md). |
| [cases_housing_ek.tsv](cases_housing_ek.tsv) | [Housing markets](../../housing/README.md). The lists for second passes, restarts and finer grids (`cases_housing_ek_*.tsv`) stay local. The earlier `cases_housing.tsv` tests a fixed access charge. |

For specialized work, see [teacher supply](../spatial_supply_audit.jl),
[fixed teacher composition](../spatial_counterfactual.jl) and
[delta-method uncertainty](../spatial_uncertainty.jl). The fertility check scripts
use local test files listed in the [run inventory](../runs/README.md#fertility).
