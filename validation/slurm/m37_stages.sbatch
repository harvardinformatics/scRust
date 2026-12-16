#!/bin/bash
# Milestone M37 (decontX's UMAP, X4): every stage of decontX's UMAP teacher-forced on M33's instrumented runs with z
# given (U0 rowVars and the top genes, U1 the PCA, U2 the neighbours, U3 the fuzzy graph and the epochs per sample,
# U4 the spectral initialisation, U6 the SGD), and the UMAP end to end against each run's umap.tsv
# (crates/decontx/tests/umap_stages.rs), tiers T and P (SCRUST_UMAP_RUNS=all), in release, under env.sh's kernel
# (Haswell: the dumps' portable profile). From the repository's top directory:
#   sbatch validation/slurm/m37_stages.sbatch
# Output: the log, data/decontx/logs/m37/<job name>-<job id>.log (one line per stage and run).
#
#SBATCH --job-name=scrust-m37-stages
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=0-03:00:00
#SBATCH --output=data/decontx/logs/m37/%x-%j.log

set -uo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
source ./env.sh
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD) dirty=$(git status --porcelain | wc -l) $(rustc --version)"
SCRUST_UMAP_RUNS=all /usr/bin/time -v cargo test -p decontx --release --test umap_stages -- --nocapture
