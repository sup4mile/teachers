#!/bin/bash
# Housing policy counterfactuals (housing_counterfactual.jl): one (case, scenario) per array task, serial Julia.
# Each task re-solves the case's benchmark, checks it against the fit's moments.toml and then solves its scenario from
# the benchmark. Tasks are the non-comment lines of CASES (default calibration/runs/exp-housing-ek-cf/cases.tsv):
#   case <TAB> scenario <TAB> the fit's options (its case line in slurm/cases_housing_ek*.tsv without --theta)
# Submit from the repository root with the stale SLURM_* variables cleared, e.g.
#   UNSET=$(env | grep -o '^SLURM[A-Z_]*' | sed 's/^/-u /' | tr '\n' ' ')
#   env $UNSET sbatch --export=ALL --array=1-16 -o /home/j/jpryan7/sp-logs/housing-ek/%x-%A_%a.out \
#       julia/spatial_model/housing/housing_counterfactual.sh
# (the -o log paths in these examples are absolute and user-specific: use your own existing directory, off ResearchDrive)
# then the tables (no solving, seconds):
#   julia --project=julia/spatial_model/calibration/estimation julia/spatial_model/housing/housing_counterfactual.jl --summary
# One fitted case by name instead (its options read from runs/exp-housing-ek/<case>/report.txt, --from-report): CF_CASE,
# with array tasks 1-8 = bench A B C B5 aA aB aC, e.g. the three supply modes of the 10% raise:
#   env $UNSET CF_CASE=sg sbatch --export=ALL --array=1-4 -o /home/j/jpryan7/sp-logs/housing-ek/%x-%A_%a.out \
#       julia/spatial_model/housing/housing_counterfactual.sh
# A requeued task reruns from the top and overwrites its directory. CODE: the frozen code tree (default housing-r1).
#SBATCH -J hek-cf
#SBATCH -p econ-grad
#SBATCH -t 01:30:00
#SBATCH -c 2
#SBATCH --mem-per-cpu 1650M
#SBATCH --export=ALL
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
export JULIA_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [ -n "${CF_CASE:-}" ]; then
    scens=(bench A B C B5 aA aB aC)
    [ "$SLURM_ARRAY_TASK_ID" -ge 1 ] && [ "$SLURM_ARRAY_TASK_ID" -le 8 ] || { echo "CF_CASE: array tasks are 1-8" >&2; exit 2; }
    name="$CF_CASE"
    scen="${scens[$((SLURM_ARRAY_TASK_ID - 1))]}"
    case_args=(--from-report)
else
    cases="${CASES:-julia/spatial_model/calibration/runs/exp-housing-ek-cf/cases.tsv}"
    line=$(grep -v '^#' "$cases" | sed -n "${SLURM_ARRAY_TASK_ID}p")
    [ -n "$line" ] || { echo "no line $SLURM_ARRAY_TASK_ID in $cases" >&2; exit 2; }
    name=$(cut -f1 <<< "$line")
    scen=$(cut -f2 <<< "$line")
    read -r -a case_args <<< "$(cut -f3 <<< "$line")"
fi
echo "host $(hostname)  job ${SLURM_JOB_ID:-}  task ${SLURM_ARRAY_TASK_ID:-}  restart ${SLURM_RESTART_COUNT:-0}  $(date)"
echo "case $name, scenario $scen: ${case_args[*]}"
exec julia --project=julia/spatial_model/calibration/estimation --heap-size-hint=2600M \
    julia/spatial_model/housing/housing_counterfactual.jl --case "$name" --scen "$scen" "${case_args[@]}" "$@"
