#!/bin/bash
# Milestone M48: the manifest's M48 section (validation/python/m48_manifest.py), which hashes the reference runs
# (~120 GB). From the repository's top directory:
#   sbatch validation/slurm/m48_manifest.sbatch
# Output: data/cellbender/m48/manifest_section.toml, to be put at the end of validation/manifest.toml.
#SBATCH -J scrust-m48-manifest
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 0-04:00:00
#SBATCH -o data/cellbender/m48/manifest_%j.log
#SBATCH -e data/cellbender/m48/manifest_%j.log
set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SLURM_SUBMIT_DIR:-$PWD}"
PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m48_manifest.py > data/cellbender/m48/manifest_section.toml
grep -c '^\[\[file\]\]' data/cellbender/m48/manifest_section.toml
