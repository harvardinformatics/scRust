#!/bin/bash
# Milestone M29 (emptyDrops R1, R2, R4, R5): the deterministic stages against M27's instrumented runs on tiers T
# and P (crates/emptydrops/tests/m29_stages.rs, tier P's test included; release build), reading each run's raw
# matrix in place. No BLAS is involved, so the kernel does not matter; env.sh's is used. From the repository's
# top directory:
#   sbatch validation/slurm/m29_stages.sbatch
# Output: data/emptydrops/m29/stages/<job id>/stages.txt (each object's line), and the sbatch log.
#
#SBATCH --job-name=scrust-m29-stages
#SBATCH -A informatics
#SBATCH --partition=shared
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=0-02:00:00
#SBATCH --output=data/emptydrops/logs/m29/%x-%j.log

set -uo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
source ./env.sh
out=data/emptydrops/m29/stages/${SLURM_JOB_ID:-$$}
mkdir -p "$out"
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD) dirty=$(git status --porcelain | wc -l) $(rustc --version)"
/usr/bin/time -v cargo test -p emptydrops --release --test m29_stages -- --include-ignored --nocapture --test-threads=1 \
    > "$out/stages.txt" 2>&1
status=$?
grep -E 'exact:|panicked|^test |test result' "$out/stages.txt"
grep -E 'Maximum resident|Elapsed \(wall' "$out/stages.txt"
exit $status
