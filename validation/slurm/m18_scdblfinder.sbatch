#!/bin/bash
# M18 (docs/PLAN.md D4, D6): reference runs of scDblFinder 1.24.10 as the fixed workflow calls it,
# on the RNA counts, from scRust's exports (validation/scdblfinder_datasets.tsv).
# Submit from the repository's top directory:
#   sbatch [--cpus-per-task=N] [--mem=..] [--time=..] [--partition=..] \
#     validation/slurm/m18_scdblfinder.sbatch <portable|production> <mode> <object> [<object> ...]
# Modes:
#   direct        validation/R/reference_scdblfinder.R on the export
#   instrumented  validation/R/instrumented_scdblfinder.R on the export (level from the table)
#   inputcheck    tier T only: validation/R/scdblfinder_input_check.R (the export against
#                 as.SingleCellExperiment(seurat, assay = "RNA") of the workflow's test object,
#                 read from the pipeline's tests/reference_outputs/, which git tracks and the
#                 production rerun does not write), then reference_scdblfinder.R on the .rds
#                 itself (run dir rds_direct-...), whose outputs must equal the direct run's
#   sct_instrumented  tier T only (M20): instrumented_scdblfinder.R --route sct on the same test object
#                 (run dir sct_instrumented-...), with stages/q0_input/ the counts it hands scDblFinder
#   sct_direct    tier T only: reference_scdblfinder.R --route sct on the same test object (run dir
#                 sct_direct-...): the call as the workflow made it before its fix (the SCT assay),
#                 for the SCT route's interim check against the test references saved before the fix
# Profiles (A5b): portable = OPENBLAS_CORETYPE=Haswell (env.sh's default); production =
# OPENBLAS_CORETYPE=auto (env.sh unsets it, so OpenBLAS detects the CPU), Sapphire Rapids nodes.
# The job checks the kernel OpenBLAS reports and stops if it is not the profile's.
# Output: data/scdblfinder/<object>/runs/<mode>-<profile>-c<cpus>/, written to a .partial
# directory first and renamed when complete; an existing run directory is never overwritten.
# /usr/bin/time -v goes to time_v.txt in the run directory.
#
#SBATCH --job-name=scrust-m18-scdbl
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
profile=$1
mode=$2
shift 2
case $profile in
    portable) expected_core=Haswell ;;
    production) export OPENBLAS_CORETYPE=auto; expected_core=SapphireRapids ;;
    *) echo "profile must be portable or production" >&2; exit 2 ;;
esac
case $mode in
    direct|instrumented|inputcheck|sct_direct|sct_instrumented) ;;
    *) echo "mode must be direct, instrumented, inputcheck, sct_direct or sct_instrumented" >&2; exit 2 ;;
esac
source ./env.sh
export SCRUST_PROFILE=$profile
cpus=${SLURM_CPUS_PER_TASK:-1}

echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS" \
     "OMP_NUM_THREADS=${OMP_NUM_THREADS:-unset} cpus=$cpus" \
     "commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
[ -x target/release/scrust ] || { echo "build scrust first: cargo build --release -p scrust" >&2; exit 2; }
fp=$(target/release/scrust fingerprint)
echo "$fp"
core=$(sed -n 's/^  "openblas_corename": "\(.*\)",$/\1/p' <<< "$fp")
if [ "$core" != "$expected_core" ]; then
    echo "profile $profile needs OpenBLAS core $expected_core, got '$core'; stopping" >&2
    exit 3
fi

R_ENV=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
RSCRIPT=(env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB PYTHONNOUSERSITE=1 "$R_ENV/bin/Rscript")

start_run() {  # dir -> sets $partial
    if [ -e "$1" ]; then echo "$1 exists; not overwriting" >&2; exit 1; fi
    partial=$1.partial.${SLURM_JOB_ID:-$$}
    rm -rf "$partial"
    mkdir -p "$partial"
    echo "$fp" > "$partial/fingerprint_wrapper.json"
}

for obj in "$@"; do
    row=$(awk -F'\t' -v o="$obj" '$1 == o' validation/scdblfinder_datasets.tsv)
    [ -n "$row" ] || { echo "unknown object $obj" >&2; exit 2; }
    tier=$(cut -f2 <<< "$row"); level=$(cut -f4 <<< "$row"); input=$(cut -f5 <<< "$row"); rds=$(cut -f9 <<< "$row")
    [ -e "$input/matrix.mtx.gz" ] || { echo "no export in $input" >&2; exit 2; }
    base=data/scdblfinder/$obj/runs
    case $mode in
        direct|instrumented)
            out=$base/$mode-$profile-c$cpus
            start_run "$out"
            script=validation/R/reference_scdblfinder.R; extra=()
            if [ "$mode" = instrumented ]; then
                script=validation/R/instrumented_scdblfinder.R; extra=(--level "${SDF_LEVEL:-$level}")
            fi
            echo "== $obj $mode $profile c$cpus -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" "$script" --input "$input" --out "$partial" "${extra[@]}"
            mv "$partial" "$out"
            ;;
        inputcheck)
            [ "$tier" = T ] && [ "$rds" != - ] || { echo "inputcheck is for tier-T objects only" >&2; exit 2; }
            case $rds in tests/reference_outputs/*) ;; *) echo "refusing to read $rds" >&2; exit 2 ;; esac
            out=$base/rds_direct-$profile-c$cpus
            start_run "$out"
            echo "== $obj inputcheck $profile c$cpus -> $out"
            "${RSCRIPT[@]}" validation/R/scdblfinder_input_check.R --rds "$PIPE/$rds" --export "$input" \
                --out "$partial/input_check.json"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" validation/R/reference_scdblfinder.R \
                --input "$PIPE/$rds" --out "$partial"
            mv "$partial" "$out"
            ;;
        sct_instrumented)
            [ "$tier" = T ] && [ "$rds" != - ] || { echo "sct_instrumented is for tier-T objects only" >&2; exit 2; }
            case $rds in tests/reference_outputs/*) ;; *) echo "refusing to read $rds" >&2; exit 2 ;; esac
            out=$base/sct_instrumented-$profile-c$cpus
            start_run "$out"
            echo "== $obj sct_instrumented $profile c$cpus -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" validation/R/instrumented_scdblfinder.R \
                --input "$PIPE/$rds" --out "$partial" --level full --route sct
            mv "$partial" "$out"
            ;;
        sct_direct)
            [ "$tier" = T ] && [ "$rds" != - ] || { echo "sct_direct is for tier-T objects only" >&2; exit 2; }
            case $rds in tests/reference_outputs/*) ;; *) echo "refusing to read $rds" >&2; exit 2 ;; esac
            out=$base/sct_direct-$profile-c$cpus
            start_run "$out"
            echo "== $obj sct_direct $profile c$cpus -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" validation/R/reference_scdblfinder.R \
                --input "$PIPE/$rds" --out "$partial" --route sct
            mv "$partial" "$out"
            ;;
    esac
done
