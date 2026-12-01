#!/bin/bash
# Step 3 planning (docs/PLAN.md Part D): validation/R/probe_scdblfinder.R on the five tier-T inputs
# of the workflow's scdblfinder rules (P1: installed code and the assay scDblFinder is given; P2: RNG
# checkpoints and xgboost's settings, the workflow's SCT route and the RNA route). Submitted twice,
# with --cpus-per-task=1 and =8, to see whether xgboost's results depend on its thread count:
#   sbatch validation/slurm/scdblfinder_probes.sbatch                    # 1 CPU
#   sbatch --cpus-per-task=8 validation/slurm/scdblfinder_probes.sbatch  # 8 CPUs
# Outputs: data/scdblfinder/probes/c<cpus>/<object>/.
#
#SBATCH --job-name=scrust-scdbl-probes
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=0-01:00:00
#SBATCH --output=%x-%j.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
export OPENBLAS_CORETYPE=auto
source ./env.sh

echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS" \
     "OMP_NUM_THREADS=${OMP_NUM_THREADS:-unset} cpus=$SLURM_CPUS_PER_TASK" \
     "commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"

R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
T=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/tests/reference_outputs/testdata/results
OUT=data/scdblfinder/probes/c$SLURM_CPUS_PER_TASK
for obj in soupx_tenx soupx_emptydrops decontx_raw_tenx decontx_raw_emptydrops cellbender_fromraw; do
    arm=${obj%_tenx}; arm=${arm%_emptydrops}
    echo "== $obj"
    env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB "$R_ENV/bin/Rscript" validation/R/probe_scdblfinder.R \
        --input "$T/$arm/seurat_${obj}_test.rds" \
        --saved "$T/scdblfinder/seurat_scdblfinder_${obj}_test.rds" \
        --out "$OUT/${obj}_test"
done
