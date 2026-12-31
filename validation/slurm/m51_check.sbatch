#!/bin/bash
# Milestone M51 (docs/PLAN.md Part H5, "Model pieces"): crates/cellbender/examples/m51_onebatch.rs on tier T and the
# eight tier P samples, against CellBender's one-batch runs (validation/slurm/m51_onebatch.sbatch): the loss, every
# site's log-density and every parameter's gradient at the initial weights and after epochs 10 and 150, ours (float32)
# and CellBender's float32 run, each against CellBender's float64 evaluation of the same batch and draws.
# From the repository's top directory:
#   sbatch validation/slurm/m51_check.sbatch
# Output: data/cellbender/m51/check/onebatch_<job id>.tsv, its log.
#SBATCH -J scrust-m51-check
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -t 0-01:00:00
#SBATCH -o data/cellbender/m51/logs/check_%j.out
#SBATCH -e data/cellbender/m51/logs/check_%j.out
set -euo pipefail
root=$(pwd)
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
source "$root/env.sh"
source "$root/validation/slurm/m48_samples.sh"
echo "host=$(hostname) OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-} commit=$(git rev-parse --short HEAD)"
cargo build --release -q -p cellbender --example m51_onebatch
out=$root/data/cellbender/m51/check/onebatch_${SLURM_JOB_ID}.tsv
mkdir -p "$(dirname "$out")"
printf 'sample\tpoint\tquantity\tn\tours_vs_f64\ttorch_f32_vs_f64\tours_vs_torch_f32\n' > "$out"
for i in "${!SAMPLES[@]}"; do
    s=${SAMPLES[$i]}
    /usr/bin/time -f "$s: %e s, %M KB" "$root/target/release/examples/m51_onebatch" "$s" "${INPUTS[$i]}" \
        "$root/data/cellbender/m51/onebatch/$s" "$root/data/cellbender/m48/runs/$s/inst/dump" "${LRS[$i]}" >> "$out"
done
echo "rows: $(($(wc -l < "$out") - 1))"
