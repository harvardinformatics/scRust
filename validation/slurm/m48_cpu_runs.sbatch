#!/bin/bash
# Milestone M48 (docs/PLAN.md Part H4; the user's approval H-5 of 2026-12-21: CPU runs on T and six P samples,
# not ghirsutum2 or eberryi): CellBender 0.3.2's own CPU path, the production command without --cuda, seed 1234,
# in the workflow's pinned image, with 32 threads on one Sapphire Rapids node. Part of the floor (H4).
#
# Array task i indexes SAMPLES of m48_samples.sh (0 test, 1 nvectensis, 2 sc109, 3 SRR18256555, 4 chickenamygdala,
# 5 obOLsample1, 8 sscovelli). From the repository's top directory (estimates from M47's probe, H1):
#   sbatch --array=0,1,3,4 -t 0-06:00:00 validation/slurm/m48_cpu_runs.sbatch
#   sbatch --array=2,5,8 -t 0-14:00:00 validation/slurm/m48_cpu_runs.sbatch
# Output: data/cellbender/m48/runs/<sample>/cpu/.
#SBATCH -J scrust-m48-cpu
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -o data/cellbender/m48/logs/cpu_%A_%a.out
#SBATCH -e data/cellbender/m48/logs/cpu_%A_%a.err
set -euo pipefail
root=$(pwd)
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
source "$root/validation/slurm/m48_samples.sh"

s=$SLURM_ARRAY_TASK_ID
sample=${SAMPLES[$s]}
input=${INPUTS[$s]}
lr=${LRS[$s]}

out=$root/data/cellbender/m48/runs/$sample/cpu
[ -e "$out" ] && { echo "exists: $out" >&2; exit 1; }
mkdir -p "$out/home"
cd "$out"
{ hostname; lscpu | grep -E "^Model name|^CPU\(s\)"; date; } > node.txt
/usr/bin/time -v -o time.txt singularity exec --cleanenv --no-home --home "$out/home" -B /n/holylfs05 "$IMG" \
    cellbender remove-background --input "$input" --output "$out/cellbender_$sample.h5" \
    --learning-rate "$lr" --cpu-threads 32 > cellbender.log 2>&1 || echo "exit $?" >> node.txt
date >> node.txt
