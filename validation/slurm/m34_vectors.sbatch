#!/bin/bash
# M34 (docs/PLAN.md F5, X0): runs validation/R/x0_vectors.R, which writes decontX's primitive vectors to
# tests/fixtures/rcompat/x0_*.tsv (rbeta; MCMCprecision's inv_digamma, dirichlet_fp, fit_dirichlet; Rcpp sugar's
# and base R's sums). Reads no .rds and uses no BLAS; on a compute node because Rcpp::cppFunction compiles
# the sugar. Submit from the repository's top directory:
#   sbatch validation/slurm/m34_vectors.sbatch
# The build directory and the log: data/decontx/x0/.
#
#SBATCH --job-name=scrust-m34-x0
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=0-00:30:00
#SBATCH --output=data/decontx/x0/%x-%j.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
export PATH=$R_ENV/bin:$PATH
mkdir -p data/decontx/x0/build
echo "host $(hostname); $(date -Is)"
env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB "$R_ENV/bin/Rscript" validation/R/x0_vectors.R \
    tests/fixtures/rcompat data/decontx/x0/build
sha256sum tests/fixtures/rcompat/x0_*.tsv
