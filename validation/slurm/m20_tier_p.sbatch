#!/bin/bash
# Milestones M20-M22 (docs/PLAN.md D5, D6): scDblFinder's Q1-Q6 on tiers T and P against the instrumented runs, all
# the scdblfinder crate's tests, the ignored tier-P ones included (crates/scdblfinder/tests/), in release. Q1-Q3 use no BLAS and are checked
# against both profiles' runs (Q5 also, from R's own PCs; Q6, xgboost, from R's own features, also at 8 threads against
# M18's 8-CPU replays); Q4 (the PCA, and Q5 chained on it) against the runs of the kernel in use, so submit once per profile:
#   sbatch validation/slurm/m20_tier_p.sbatch portable
#   sbatch validation/slurm/m20_tier_p.sbatch production
# From the repository's top directory. Output: the job log (%x-%j.sbatch.log, or --output).
#
#SBATCH --job-name=scrust-m20-tier-p
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=0-03:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
profile=${1:?usage: m20_tier_p.sbatch <portable|production> [test filter]}
case $profile in
    portable) ;;
    production) export OPENBLAS_CORETYPE=auto ;;
    *) echo "profile must be portable or production" >&2; exit 2 ;;
esac
source ./env.sh
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)" \
     "commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown) OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto}"
/usr/bin/time -v cargo test --release -p scdblfinder -- --include-ignored --nocapture ${2:-} 2>&1
