#!/bin/bash
# M41 (docs/PLAN.md G4, G6): reference data for SoupX (1.6.2) as the workflow's soupx.R calls it. Submit from the
# repository's top directory:
#   sbatch [--cpus-per-task=N] [--mem=..] [--time=..] \
#     validation/slurm/m41_soupx.sbatch <portable|production> <mode> [<run> ...]
# Modes:
#   probe         validation/R/probe_soupx.R (P1-P4); no run
#   direct        validation/R/reference_soupx.R as the workflow (the base object's clusters), and the chain
#   force         validation/R/reference_soupx.R --mode force (contaminationRange = c(0.6, 0.8): the script's
#                 forceAccept fallback), no chain
#   cells         validation/R/reference_soupx.R --mode cells (adjustCounts(clusters = FALSE)), no chain
#   instrumented  validation/R/instrumented_soupx.R (every stage; --alloc full on tier T, digests on P)
#   export        validation/R/export_soupx.R on the run's saved .rds (tier T: the pipeline's
#                 tests/reference_outputs/, which git tracks; P and F: the rerun's results/soupx/), its base
#                 object's SHA-256 checked against M33's export of its labels
# Runs: validation/soupx_datasets.tsv (T, P), then validation/soupx_panel.tsv (the 60). Paths not starting with /
# are relative to the pipeline repo, which is only read.
# Profiles (A5b): portable = OPENBLAS_CORETYPE=Haswell (env.sh's default); production = OPENBLAS_CORETYPE=auto
# on Sapphire Rapids. The job checks the kernel OpenBLAS reports and stops if it is not the profile's.
# Output: data/soupx/<run>/runs/<mode>-<profile>-c<cpus>/ (probe: data/soupx/probes/<profile>/, export:
# data/soupx/<run>/export/), written to a .partial directory first and renamed when complete; an existing
# directory is never overwritten. /usr/bin/time -v goes to time_v.txt.
#
#SBATCH --job-name=scrust-m41-sx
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
    probe|direct|force|cells|instrumented|export) ;;
    *) echo "mode must be probe, direct, force, cells, instrumented or export" >&2; exit 2 ;;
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
abs() { case $1 in /*) echo "$1" ;; *) echo "$PIPE/$1" ;; esac; }

if [ "$mode" = probe ]; then
    out=data/soupx/probes/$profile
    start_run "$out"
    "${RSCRIPT[@]}" validation/R/probe_soupx.R --out "$partial"
    mv "$partial" "$out"
    exit 0
fi

for run in "$@"; do
    # run, tier, arm, sample, filtered, raw, base, saved: the first eight columns of both tables
    table=validation/soupx_datasets.tsv
    grep -q "^$run	" "$table" || table=validation/soupx_panel.tsv
    row=$(awk -F'\t' -v o="$run" 'NR > 1 && $1 == o { print $5 "\t" $6 "\t" $7 "\t" $8 }' "$table")
    tier=$(awk -F'\t' -v o="$run" 'NR > 1 && $1 == o { print $2 }' "$table")
    [ -n "$row" ] || { echo "unknown run $run" >&2; exit 2; }
    filtered=$(abs "$(cut -f1 <<< "$row")"); raw=$(abs "$(cut -f2 <<< "$row")")
    base=$(abs "$(cut -f3 <<< "$row")"); saved=$(cut -f4 <<< "$row")
    dir=data/soupx/$run
    case $mode in
        direct|force|cells|instrumented)
            out=$dir/runs/$mode-$profile-c$cpus
            start_run "$out"
            case $mode in
                direct) script=validation/R/reference_soupx.R; extra=(--mode workflow --cluster yes) ;;
                force) script=validation/R/reference_soupx.R; extra=(--mode force --cluster no) ;;
                cells) script=validation/R/reference_soupx.R; extra=(--mode cells --cluster no) ;;
                instrumented) script=validation/R/instrumented_soupx.R
                              if [ "$tier" = T ]; then extra=(--alloc full); else extra=(--alloc digest); fi ;;
            esac
            echo "== $run $mode $profile c$cpus -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" "$script" --run "$run" --filtered "$filtered" \
                --raw "$raw" --base "$base" --out "$partial" ${extra[@]+"${extra[@]}"}
            mv "$partial" "$out"
            ;;
        export)
            case $saved in tests/reference_outputs/*|results/soupx/*) ;; *) echo "refusing to read $saved" >&2; exit 2 ;; esac
            out=$dir/export
            start_run "$out"
            echo "== $run export -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" validation/R/export_soupx.R \
                --run "$run" --saved "$PIPE/$saved" --base "$base" --m33_base "data/decontx/$run/export/base" \
                --out "$partial"
            mv "$partial" "$out"
            ;;
    esac
done
