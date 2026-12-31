#!/bin/bash
# Milestone M51 (docs/PLAN.md H3; H5's "Threads" row is M52's): the port's training at different thread counts gives the
# same bits: tier T's whole training at 1 and 32 threads, and sc109's first two epochs at 8 and 32, each file compared.
# From the repository's top directory:
#   sbatch validation/slurm/m51_threads.sbatch
# Output: data/cellbender/m51/threads/ and its log.
#SBATCH -J scrust-m51-threads
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 32
#SBATCH --mem=32G
#SBATCH -t 0-01:00:00
#SBATCH -o data/cellbender/m51/logs/threads_%j.out
#SBATCH -e data/cellbender/m51/logs/threads_%j.out
set -euo pipefail
root=$(pwd)
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
source "$root/env.sh"
export OPENBLAS_CORETYPE=auto
source "$root/validation/slurm/m48_samples.sh"
echo "host=$(hostname) commit=$(git rev-parse --short HEAD)"
out=$root/data/cellbender/m51/threads/$SLURM_JOB_ID
mkdir -p "$out"
bin=$root/target/release/examples/m51_train
"$bin" test "${INPUTS[0]}" 0.0001 "$out/test_t1" --threads 1 2>/dev/null
"$bin" test "${INPUTS[0]}" 0.0001 "$out/test_t32" --threads 32 2>/dev/null
"$bin" sc109 "${INPUTS[2]}" 0.0001 "$out/sc109_t8" --threads 8 --epochs 2 2>/dev/null
"$bin" sc109 "${INPUTS[2]}" 0.0001 "$out/sc109_t32" --threads 32 --epochs 2 2>/dev/null
for pair in "test_t1 test_t32" "sc109_t8 sc109_t32"; do
    set -- $pair
    for f in train_elbo.npy test_elbo.npy ambient.npy cell_probability.npy; do
        if [ -e "$out/$1/$f" ]; then
            if cmp -s "$out/$1/$f" "$out/$2/$f"; then echo "$1 vs $2: $f identical"; else echo "$1 vs $2: $f DIFFERS"; fi
        fi
    done
done
