#!/bin/bash
# Milestone M48 (docs/PLAN.md Part H, decision H-3): hdf5io's reader of Cell Ranger's .h5 against the
# Matrix Market directory beside it, for the 30 inputs of the CellBender panel
# (validation/cellbender_panel.tsv): the counts (explicit zeros included), the sparsity pattern, the
# barcodes and the feature lines must be identical. The ignored test of crates/hdf5io/tests/tenx.rs.
# From the repository's top directory:
#   sbatch validation/slurm/m48_h5.sbatch
# Output: data/cellbender/m48/logs/h5_<job id>.out.
#SBATCH -J scrust-m48-h5
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 0-01:30:00
#SBATCH -o data/cellbender/m48/logs/h5_%j.out
#SBATCH -e data/cellbender/m48/logs/h5_%j.out
set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source ./env.sh
echo "host=$(hostname) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
cargo test --release -p hdf5io --test tenx -- --ignored --nocapture panel_h5_equals_directories
