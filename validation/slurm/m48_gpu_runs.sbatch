#!/bin/bash
# Milestone M48 (docs/PLAN.md Part H4; the user's approval H-5 of 2026-12-21): CellBender 0.3.2's reference runs on
# the gpu partition, in the workflow's pinned image (cellbender@sha256:093f2caf..., cached by Snakemake as
# b4dd971feee1dd46881b72739f4f4937.simg), with the workflow's resources (one A100, one CPU, 50000 MB).
#
# Nine samples (tier T and the eight of tier P) times seven variants; array task i (0-62): sample SAMPLES[i / 7],
# variant VARIANTS[i % 7]:
#   prod     the production command again, `cellbender remove-background --cuda ...` (the repeat run);
#   inst     the same through validation/python/cellbender_launch.py with CB_DUMP set (the instrumented run);
#   seed1-5  the same through the launcher with CB_SEED=1..5 and no dumps (the floor).
# Each run has its own directory as its working directory, as the workflow's wrapper gives each run (so its own
# ckpt.tar.gz), and the learning rate of the run the workflow kept (chickenamygdala: the re-run's 5e-05).
# From the repository's top directory (ghirsutum2, tasks 42-48, takes ~2 h on the GPU against <= 45 min for the rest):
#   sbatch --array=0-41,49-62 -t 0-02:30:00 validation/slurm/m48_gpu_runs.sbatch
#   sbatch --array=42-48 -t 0-05:00:00 validation/slurm/m48_gpu_runs.sbatch
# Output: data/cellbender/m48/runs/<sample>/<variant>/ (CellBender's files, its log, the dumps, /usr/bin/time -v).
#SBATCH -J scrust-m48-gpu
#SBATCH -A informatics
#SBATCH -p gpu
#SBATCH --gres=gpu:1
#SBATCH -c 1
#SBATCH --mem=50000M
#SBATCH -o data/cellbender/m48/logs/gpu_%A_%a.out
#SBATCH -e data/cellbender/m48/logs/gpu_%A_%a.err
set -euo pipefail
root=$(pwd)
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
source "$root/validation/slurm/m48_samples.sh"

VARIANTS=(prod inst seed1 seed2 seed3 seed4 seed5)
i=$SLURM_ARRAY_TASK_ID
s=$((i / 7))
sample=${SAMPLES[$s]}
input=${INPUTS[$s]}
lr=${LRS[$s]}
variant=${VARIANTS[$((i % 7))]}

out=$root/data/cellbender/m48/runs/$sample/$variant
[ -e "$out" ] && { echo "exists: $out" >&2; exit 1; }
mkdir -p "$out/home"
cd "$out"
{ hostname; nvidia-smi --query-gpu=name,driver_version,uuid --format=csv,noheader; date; } > node.txt

cb=(cellbender)
envs=()
case $variant in
    prod) ;;
    inst) cb=(python -I "$root/validation/python/cellbender_launch.py"); envs=(--env "CB_DUMP=$out/dump") ;;
    seed*) cb=(python -I "$root/validation/python/cellbender_launch.py"); envs=(--env "CB_SEED=${variant#seed}") ;;
esac
# HOME inside the container is the run's own directory, so nothing is written to the user's home
/usr/bin/time -v -o time.txt singularity exec --nv --cleanenv "${envs[@]}" --no-home --home "$out/home" \
    -B /n/holylfs05 "$IMG" \
    "${cb[@]}" remove-background --cuda --input "$input" --output "$out/cellbender_$sample.h5" \
    --learning-rate "$lr" > cellbender.log 2>&1 || echo "exit $?" >> node.txt
date >> node.txt
