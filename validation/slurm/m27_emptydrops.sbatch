#!/bin/bash
# M27 (docs/PLAN.md E4, E6): reference data for emptyDrops (DropletUtils 1.30.0) as the workflow's
# emptydrops.R calls it. Submit from the repository's top directory:
#   sbatch [--cpus-per-task=N] [--mem=..] [--time=..] \
#     validation/slurm/m27_emptydrops.sbatch <portable|production> <mode> [<object> ...]
# Modes:
#   probe         validation/R/probe_emptydrops.R (P1: installed functions against the tarballs); no object
#   direct        validation/R/reference_emptydrops.R on the object's raw matrix, with the chain (--cluster yes)
#   instrumented  validation/R/instrumented_emptydrops.R on the object's raw matrix
#   export        validation/R/export_emptydrops.R on the object's saved .rds (tier T: the pipeline's
#                 tests/reference_outputs/, which git tracks; P and F: the rerun's results/)
# Objects: validation/emptydrops_datasets.tsv (T, P), then validation/emptydrops_panel.tsv (the 30; export only).
# Profiles (A5b): portable = OPENBLAS_CORETYPE=Haswell (env.sh's default); production = OPENBLAS_CORETYPE=auto
# on Sapphire Rapids. The job checks the kernel OpenBLAS reports and stops if it is not the profile's.
# Output: data/emptydrops/<object>/runs/<mode>-<profile>-c<cpus>/ (probe: data/emptydrops/probes/<profile>/,
# export: data/emptydrops/<object>/export/), written to a .partial directory first and renamed when
# complete; an existing directory is never overwritten. /usr/bin/time -v goes to time_v.txt.
#
#SBATCH --job-name=scrust-m27-ed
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
    probe|direct|instrumented|export) ;;
    *) echo "mode must be probe, direct, instrumented or export" >&2; exit 2 ;;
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

if [ "$mode" = probe ]; then
    out=data/emptydrops/probes/$profile
    start_run "$out"
    "${RSCRIPT[@]}" validation/R/probe_emptydrops.R --out "$partial"
    mv "$partial" "$out"
    exit 0
fi

for obj in "$@"; do
    row=$(awk -F'\t' -v o="$obj" 'NR > 1 && $1 == o { print $1 "\t" $2 "\t" $3 "\t" $4 }' validation/emptydrops_datasets.tsv)
    [ -n "$row" ] || row=$(awk -F'\t' -v o="$obj" 'NR > 1 && $1 == o { print $1 "\t" $2 "\t" $3 "\t" $4 }' validation/emptydrops_panel.tsv)
    [ -n "$row" ] || { echo "unknown object $obj" >&2; exit 2; }
    tier=$(cut -f2 <<< "$row"); raw=$(cut -f3 <<< "$row"); saved=$(cut -f4 <<< "$row")
    base=data/emptydrops/$obj
    case $mode in
        direct|instrumented)
            out=$base/runs/$mode-$profile-c$cpus
            start_run "$out"
            script=validation/R/reference_emptydrops.R
            [ "$mode" = instrumented ] && script=validation/R/instrumented_emptydrops.R
            echo "== $obj $mode $profile c$cpus -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" "$script" --raw "$raw" --sample "$obj" --out "$partial"
            mv "$partial" "$out"
            ;;
        export)
            case $saved in tests/reference_outputs/*|results/emptydrops/*) ;; *) echo "refusing to read $saved" >&2; exit 2 ;; esac
            out=$base/export
            start_run "$out"
            echo "== $obj export -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" validation/R/export_emptydrops.R \
                --object "$obj" --rds "$PIPE/$saved" --out "$partial"
            mv "$partial" "$out"
            ;;
    esac
done
