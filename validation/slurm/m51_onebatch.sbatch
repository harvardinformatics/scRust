#!/bin/bash
# Milestone M51 (docs/PLAN.md Part H5, "Model pieces"; the user's approval of 2026-12-28): CellBender 0.3.2's one-batch
# forward and backward pass on the CPU, in the workflow's pinned image, from the instrumented runs' dumped parameters
# (M48): validation/python/m51_onebatch.py on tier T and the eight tier P samples (array task i: SAMPLES[i]).
# From the repository's top directory:
#   sbatch --array=0-8 validation/slurm/m51_onebatch.sbatch
# Output: data/cellbender/m51/onebatch/<sample>/ (see the script), its log, /usr/bin/time -v.
#SBATCH -J scrust-m51-onebatch
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 2
#SBATCH --mem=64G
#SBATCH -t 0-03:00:00
#SBATCH -o data/cellbender/m51/logs/onebatch_%A_%a.out
#SBATCH -e data/cellbender/m51/logs/onebatch_%A_%a.err
set -euo pipefail
root=$(pwd)
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
source "$root/validation/slurm/m48_samples.sh"

i=$SLURM_ARRAY_TASK_ID
sample=${SAMPLES[$i]}
input=${INPUTS[$i]}
lr=${LRS[$i]}
inst=$root/data/cellbender/m48/runs/$sample/inst

out=$root/data/cellbender/m51/onebatch/$sample
[ -e "$out" ] && { echo "exists: $out" >&2; exit 1; }
mkdir -p "$out" "$root/data/cellbender/m51/home"
work=$(mktemp -d "$root/data/cellbender/m51/work_${sample}_XXXX")
cd "$work"
{ hostname; lscpu | grep 'Model name'; date; } > "$out/node.txt"
# HOME inside the container is the project's own directory, so nothing is written to the user's home
/usr/bin/time -v -o "$out/time.txt" singularity exec --cleanenv --env OMP_NUM_THREADS=1 --env MKL_NUM_THREADS=1 \
    --no-home --home "$root/data/cellbender/m51/home" -B /n/holylfs05 "$IMG" \
    python -I "$root/validation/python/m51_onebatch.py" "$out" "$inst/ckpt.tar.gz" "$inst/dump/weights" \
    remove-background --input "$input" --output "$work/cellbender_$sample.h5" --learning-rate "$lr" --cpu-threads 1 \
    > "$out/cellbender.log" 2>&1
date >> "$out/node.txt"
cd "$root"
rm -rf "$work"
