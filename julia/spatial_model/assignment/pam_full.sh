#!/bin/bash
# The experiments of pam_full.jl, one case per array task (serial code: 1 CPU each). Submit from the repository root:
#   sbatch --array=1-18 julia/spatial_model/assignment/pam_full.sh          (all cases; `pam_full.jl list` shows them)
#   sbatch julia/spatial_model/assignment/pam_full.sh base:9                 (one case by name)
# Each case writes julia/spatial_model/assignment/pam_full_runs/<case>.txt; collect them with
#   julia --project=julia julia/spatial_model/assignment/pam_full.jl assemble
# A requeued task reruns its case from the top and overwrites its file.
#SBATCH -J pam-full
#SBATCH -p econ-grad
#SBATCH -t 24:00:00
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH --export=ALL
# NOTE: absolute, user-specific path. Logs go to NFS, not the repository, so that a failed ResearchDrive
# mount cannot stop the job at startup. Point it at your own existing directory (or pass sbatch -o).
#SBATCH -o /home/j/jpryan7/slurm-logs/pam_full/%x-%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "host $(hostname)  job ${SLURM_JOB_ID:-}  task ${SLURM_ARRAY_TASK_ID:-}  restart ${SLURM_RESTART_COUNT:-0}  $(date)"
exec julia --project=julia julia/spatial_model/assignment/pam_full.jl "${1:-${SLURM_ARRAY_TASK_ID}}"
