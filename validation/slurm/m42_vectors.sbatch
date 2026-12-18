#!/bin/bash
# M42 (docs/PLAN.md G5, S0): runs validation/R/s0_vectors.R, which writes SoupX's primitive vectors to
# tests/fixtures/nmath/s0_*.tsv (dgamma, pgamma, ppois, qgamma, pnorm, dbinom, dhyper and phyper, which.max,
# rbinom with R's stream) and the collation of every run's features to data/soupx/s0/collation/ (R's
# levels(factor()) of the names Read10X gives, under LC_COLLATE en_US.UTF-8: ICU's root collator). The
# fixtures are then gzipped with gzip -9n (M40's rule for committed fixtures). Reads no .rds and uses no BLAS.
# Submit from the repository's top directory:
#   sbatch validation/slurm/m42_vectors.sbatch
# The log: data/soupx/s0/.
#
#SBATCH --job-name=scrust-m42-s0
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=0-00:30:00
#SBATCH --output=data/soupx/s0/%x-%j.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
export PATH=$R_ENV/bin:$PATH
# the workflow's jobs ran under this collation (M41's [soupx.collation])
export LANG=en_US.UTF-8 LC_COLLATE=en_US.UTF-8
unset LC_ALL
echo "host $(hostname); $(date -Is)"
mkdir -p tests/fixtures/nmath data/soupx/s0/collation
rm -f tests/fixtures/nmath/s0_*
env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB "$R_ENV/bin/Rscript" validation/R/s0_vectors.R \
    tests/fixtures/nmath data/soupx/s0/collation
sha256sum tests/fixtures/nmath/s0_*
gzip -9n tests/fixtures/nmath/s0_*
ls -l tests/fixtures/nmath
