#!/bin/bash
# Milestone M49 (docs/PLAN.md Part H, H2): numpy 1.21.6's own outputs in CellBender's image, the vectors of
# crates/cellbender/tests/npmath.rs (np.log, np.exp: numpy's AVX512F kernels on these nodes) and
# crates/cellbender/tests/npsort.rs (np.argsort, np.sort: its introsort), including the per-barcode counts
# of the test sample and sc109. From the repository's top directory:
#   sbatch validation/slurm/m49_vectors.sbatch
# Output: data/cellbender/m49/npmath/, data/cellbender/m49/npsort/; log data/cellbender/m49/logs/vectors_<job id>.out.
#SBATCH -J scrust-m49-vectors
#SBATCH -A informatics
#SBATCH -p sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 0-01:00:00
#SBATCH -o data/cellbender/m49/logs/vectors_%j.out
#SBATCH -e data/cellbender/m49/logs/vectors_%j.out
set -euo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source validation/slurm/m48_samples.sh
top=$PWD
echo "host=$(hostname) $(lscpu | grep '^Model name')"
mkdir -p data/cellbender/m49/npmath/home data/cellbender/m49/npsort
img() { singularity exec --cleanenv --no-home --home "$top/data/cellbender/m49/npmath/home" -B /n/holylfs05 "$IMG" python -I "$@"; }
(cd data/cellbender/m49/npmath && img "$top/validation/python/m49_npmath_vectors.py")
img validation/python/m49_npsort_vectors.py data/cellbender/m49/npsort "${INPUTS[0]}" "${INPUTS[2]}"
