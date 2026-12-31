#!/bin/bash
# Milestone M51 (docs/PLAN.md Part H5, "Trained model"; H6): the port's training on tier T and the eight tier P samples
# (array task i: SAMPLES[i]), 150 epochs at the kept run's learning rate, 32 threads, the production profile
# (OPENBLAS_CORETYPE=auto; the products run as single-threaded sgemm tiles on the port's own threads), then
# validation/python/m51_grade.py against CellBender's floor (M48).
# From the repository's top directory:
#   sbatch --array=0-5,7-8 -t 0-03:00:00 validation/slurm/m51_train.sbatch
#   sbatch --array=6 -t 0-08:00:00 validation/slurm/m51_train.sbatch      # ghirsutum2
# Output: data/cellbender/m51/train/<sample>/ (the trained model's outputs, run.tsv, /usr/bin/time -v, grade.tsv).
#SBATCH -J scrust-m51-train
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 32
#SBATCH --mem=48G
#SBATCH -o data/cellbender/m51/logs/train_%A_%a.out
#SBATCH -e data/cellbender/m51/logs/train_%A_%a.out
set -euo pipefail
root=$(pwd)
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
source "$root/env.sh"
export OPENBLAS_CORETYPE=auto
source "$root/validation/slurm/m48_samples.sh"
i=$SLURM_ARRAY_TASK_ID
sample=${SAMPLES[$i]}
out=$root/data/cellbender/m51/train/$sample
[ -e "$out" ] && { echo "exists: $out" >&2; exit 1; }
mkdir -p "$out"
echo "host=$(hostname) cpu='$(lscpu | grep 'Model name' | sed 's/.*: *//')' OPENBLAS_CORETYPE=$OPENBLAS_CORETYPE commit=$(git rev-parse --short HEAD) $(rustc --version)"
/usr/bin/time -v -o "$out/time.txt" "$root/target/release/examples/m51_train" "$sample" "${INPUTS[$i]}" "${LRS[$i]}" "$out" --threads 32
PYTHONNOUSERSITE=1 "$root/.envs/loaders-py/bin/python" -I "$root/validation/python/m51_grade.py" "$root/data/cellbender/m51/train" "$sample" > "$out/grade.tsv"
cat "$out/grade.tsv"
