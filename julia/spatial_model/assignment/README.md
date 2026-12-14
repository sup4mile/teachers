# Assignment of teachers to students

Models in which a student's teacher depends on her rank in ability. A student's rank among the students schooled in
her location and her teacher's rank among the teachers working there are linked by a Gaussian copula with correlation
ϱ: ϱ = 0 is random assignment and ϱ = 1 is positive assortative matching (PAM). Classes are equal-sized.

| File | Content |
| --- | --- |
| `pam_toy.jl` | One location, uncalibrated. Output: `pam_toy_output.txt`. |
| `pam_spatial.jl` | Several locations with migration and local taxes, uncalibrated. Output: `pam_spatial_output.txt`. |
| `pam_core.jl` | PAM in the full spatial model: the grid wrapper `PamGrid`, the cell rules and the solver `solve_ge_pam`. Extends the constant-class-size model of `../spatial_continuous.jl` without editing it. Loaded by `pam_full.jl` and by the calibration. |
| `pam_full.jl`, `pam_full.sh` | Experiments and checks with `pam_core.jl` (SLURM array). Output: `pam_full_output.txt`, assembled from the per-case files in `pam_full_runs/` (local). |

## Calibration

The calibration supports PAM through `--external pam=1` with `--fix varrho=x` or `--free varrho`
(`../calibration/spatial_cli.jl`). The November 18 round refitted the simple constant-class-size model at
ϱ ∈ {0, 0.25, 0.5, 0.75, 0.9, 1} and estimated ϱ on the mother–child score correlation:

- The model fits its eight targets at every ϱ, and ϱ = 0 reproduces the random-assignment fit.
- The estimate of ϱ is the corner ϱ = 1, but it is not informative: the first stage sets the persistence of ability
  to the same correlation. With a more persistent ability process the estimate is interior (0.79 at ρz = 0.65, 0.53
  at 0.75).
- At the first-stage ability dispersion PAM overshoots the wage slope. Re-estimating the dispersion removes that, but
  drives it to its lower bound at ϱ = 1.
- PAM creates no sorting of households across locations.

Summary: [`../calibration/spatial_calibration.md`](../calibration/spatial_calibration.md#assortative-assignment-of-teachers-within-a-location).
Details: [`../calibration/runs/pam-20261118/RESULTS.md`](../calibration/runs/pam-20261118/RESULTS.md) and the
[calibration log](../calibration/calibration_log.md#assortative-assignment-of-teachers-within-a-location-2026-11-18).
