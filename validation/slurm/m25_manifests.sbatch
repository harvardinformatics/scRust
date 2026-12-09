#!/bin/bash
# Milestone M25: the manifests check of validation/slurm/m25_panel.sbatch, made again on its finished runs.
# The panel's first array (job 610830) also validated two/run as one output; its manifest is scrust
# scdblfinder's, made before scrust cluster wrote singlets_clusters/ there, so that check failed on every
# object by construction while the run's own checks (saved, a_files, b_saved) held. The wrapper now checks
# inprocess/run (with its nested output) and the second command's output, two/run/singlets_clusters; this
# job does the same on each data/scdblfinder/m25/<object>/, into checks/manifests.txt. It hashes files and
# reads no .rds. From the repository's top directory:
#   SCRUST_BIN=<copy> sbatch validation/slurm/m25_manifests.sbatch
#
#SBATCH --job-name=scrust-m25-manifests
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=0-02:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
bin=$(realpath "${SCRUST_BIN:-target/release/scrust}")
echo "host=$(hostname) binary=$bin sha256=$(sha256sum "$bin" | cut -c1-16) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
n=0 bad=0
for d in data/scdblfinder/m25/*/; do
    case $d in *.partial.*) continue ;; esac
    n=$((n + 1))
    if { "$bin" validate manifest --dir "$d/inprocess/run" && "$bin" validate manifest --dir "$d/two/run/singlets_clusters"; } > "$d/checks/manifests.txt" 2>&1; then
        echo "$(basename "$d"): manifests identical"
    else
        echo "$(basename "$d"): manifests DIFFER" >&2
        bad=$((bad + 1))
    fi
done
echo "manifests: $((n - bad)) of $n pass"
[ $bad -eq 0 ]
