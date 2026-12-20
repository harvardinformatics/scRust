#!/bin/bash
# Milestone M47 (docs/PLAN.md Part H, planning; A7: "whether Rust can beat GPU PyTorch on speed needs checking before
# committing to it"): a timing probe of CellBender 0.3.2 itself on CPU, the workflow's pinned image
# (cellbender@sha256:093f2caf..., cached by Snakemake as b4dd971feee1dd46881b72739f4f4937.simg), without --cuda, on
# one Sapphire Rapids node with 32 threads. Not a reference run: --epochs 10 instead of 150, so its outputs are not
# the workflow's and are kept only as the probe's record. The per-epoch times set against the GPU's in the
# production logs (results/logs/cellbender/) show what a CPU implementation is up against.
#
# One array task per sample (task i: SAMPLES[i-1]). From the repository's top directory:
#   sbatch --array=1-3 validation/slurm/m47_cpu_probe.sbatch
# Output: data/cellbender/m47/probe/<sample>/ (cellbender's own files, its log, /usr/bin/time -v).
#SBATCH -J scrust-m47-probe
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 32
#SBATCH --mem=96G
#SBATCH -t 0-04:00:00
#SBATCH -o data/cellbender/m47/logs/probe_%A_%a.out
#SBATCH -e data/cellbender/m47/logs/probe_%A_%a.err
set -euo pipefail
root=$(pwd)
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

counts=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/data/count_outputs
SAMPLES=(nvectensis sc109 obOLsample1)
INPUTS=("$counts/nematostella_vectensis/raw_feature_bc_matrix.h5" "$counts/osativa_sc109/raw_feature_bc_matrix.h5"
        "$counts/ob_OL_sample1/raw_feature_bc_matrix.h5")
i=$((SLURM_ARRAY_TASK_ID - 1))
sample=${SAMPLES[$i]}
input=${INPUTS[$i]}
img=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/.snakemake/singularity/b4dd971feee1dd46881b72739f4f4937.simg

out=$root/data/cellbender/m47/probe/$sample
[ -e "$out" ] && { echo "exists: $out" >&2; exit 1; }
mkdir -p "$out/home"
cd "$out"
{ hostname; lscpu | grep -E "^Model name|^CPU\(s\)"; date; } > node.txt
# HOME inside the container is the run's own directory, so nothing is written to the user's home
/usr/bin/time -v -o time.txt singularity exec --cleanenv --no-home --home "$out/home" -B /n/holylfs05 "$img" \
    cellbender remove-background --input "$input" --output "$out/cellbender_$sample.h5" \
    --learning-rate 0.0001 --epochs 10 --cpu-threads 32 > cellbender.log 2>&1 || echo "exit $?" >> node.txt
date >> node.txt
