#!/bin/bash
# Milestone M48 (docs/PLAN.md Part H, P4): the probe's threads on 32 cores, OpenBLAS's and its own set apart
# (P4_BLAS_THREADS), on sc109 and ghirsutum2: whether 32 + 32 threads oversubscribe the job's cores (OpenBLAS's
# threads keep spinning after a product while the probe's own run). Same node type and profile as m48_p4.sbatch.
#   sbatch validation/slurm/m48_p4_threads.sbatch
# Output: data/cellbender/m48/p4/p4_threads_<job id>.tsv.
#SBATCH -J scrust-m48-p4t
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 32
#SBATCH --mem=48G
#SBATCH -t 0-01:00:00
#SBATCH -o data/cellbender/m48/logs/p4t_%j.out
#SBATCH -e data/cellbender/m48/logs/p4t_%j.out
set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SLURM_SUBMIT_DIR:-$PWD}"
export OPENBLAS_CORETYPE=auto
source ./env.sh
source validation/slurm/m48_samples.sh
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
lscpu | grep -E "^Thread|^Core|^Socket|^NUMA node" ; taskset -cp $$
cargo build --release -p cellbender --example p4
out=data/cellbender/m48/p4/p4_threads_${SLURM_JOB_ID}.tsv
: > "$out"
panel=validation/cellbender_panel.tsv
for s in 2 6; do
    sample=${SAMPLES[$s]}
    sizes=$(awk -F'\t' -v s="$sample" 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next} $1==s{print $c["features_analysed"], $c["probable_cells"]+$c["additional_barcodes"], $c["empty_droplets"]}' "$panel")
    for bt in 8 16 24 32; do
        # shellcheck disable=SC2086
        P4_BLAS_THREADS=$bt target/release/examples/p4 "$sample" "${INPUTS[$s]}" $sizes 10 8,16,24,32 | { [ -s "$out" ] && tail -n +2 || cat; } >> "$out"
    done
done
cat "$out"
