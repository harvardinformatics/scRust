#!/bin/bash
# Milestone M35 (decontX, the EM with the clusters given): X1-X3 on all twenty instrumented runs (M33's twelve, and M35's eight without a background; tiers T and
# P, z given and z = NULL; crates/decontx/tests/x123_decontx.rs), in release. `cargo test` checks tier T's four runs
# by default; SCRUST_X123_RUNS=all adds tier P's eight, whose raw matrices reach 142 million entries. No BLAS is
# involved, so the kernel does not matter; env.sh's is used. From the repository's top directory:
#   sbatch validation/slurm/m35_x123.sbatch
# Output: the log, data/decontx/logs/m35/<job name>-<job id>.log (one line per run, then the test's result and
# /usr/bin/time -v's report).
#
#SBATCH --job-name=scrust-m35-x123
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=0-02:00:00
#SBATCH --output=data/decontx/logs/m35/%x-%j.log

set -uo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
source ./env.sh
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD) dirty=$(git status --porcelain | wc -l) $(rustc --version)"
SCRUST_X123_RUNS=all /usr/bin/time -v cargo test -p decontx --release --test x123_decontx -- --nocapture
