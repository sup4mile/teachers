#!/bin/bash
# Tests of the housing sector (test_housing.jl): serial code, 1 CPU per task. Submit from the repository root, after
# clearing stale SLURM variables if the shell carries them:
#   sbatch --array=1-2 julia/spatial_model/housing/test_housing.sh     (task 1: the toy group, task 2: the baseline group)
#   sbatch julia/spatial_model/housing/test_housing.sh                 (both groups in one task)
#   sbatch julia/spatial_model/housing/test_housing.sh toy             (one group by name)
# Each run writes julia/spatial_model/housing/test_housing_output[_<group>].txt and exits 1 if a check fails.
# A requeued task reruns from the top and overwrites its file.
#SBATCH -J housing-test
#SBATCH -p econ-grad
#SBATCH -t 02:00:00
#SBATCH -c 1
#SBATCH --mem=3G
#SBATCH --export=ALL
#SBATCH -o julia/spatial_model/calibration/slurm/logs/%x-%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "host $(hostname)  job ${SLURM_JOB_ID:-}  task ${SLURM_ARRAY_TASK_ID:-}  restart ${SLURM_RESTART_COUNT:-0}  $(date)"
groups=("$@")
if [ ${#groups[@]} -eq 0 ] && [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
    case "$SLURM_ARRAY_TASK_ID" in
        1) groups=(toy) ;;
        2) groups=(base) ;;
        *) echo "array task $SLURM_ARRAY_TASK_ID: tasks are 1 (toy) and 2 (base)" >&2; exit 2 ;;
    esac
fi
exec julia --project=julia/spatial_model/calibration/estimation julia/spatial_model/housing/test_housing.jl "${groups[@]}"
