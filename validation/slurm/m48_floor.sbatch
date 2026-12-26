#!/bin/bash
# Milestone M48 (docs/PLAN.md Part H4, H5): the floor, validation/python/m48_floor.py, over the runs of
# m48_gpu_runs.sbatch and m48_cpu_runs.sbatch and the workflow's kept runs (read only). From the repository's top
# directory:
#   sbatch validation/slurm/m48_floor.sbatch
# Output: data/cellbender/m48/floor/ (floor.tsv, floor_long.tsv), the log in data/cellbender/m48/logs/.
#SBATCH -J scrust-m48-floor
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 0-02:00:00
#SBATCH -o data/cellbender/m48/logs/floor_%j.out
#SBATCH -e data/cellbender/m48/logs/floor_%j.out
set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SLURM_SUBMIT_DIR:-$PWD}"
echo "host=$(hostname) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m48_floor.py
