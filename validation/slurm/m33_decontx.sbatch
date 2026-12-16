#!/bin/bash
# M33 (docs/PLAN.md F4, F6): reference data for decontX (1.8.0) as the workflow's decontx.R calls it. Submit
# from the repository's top directory:
#   sbatch [--cpus-per-task=N] [--mem=..] [--time=..] \
#     validation/slurm/m33_decontx.sbatch <portable|production> <mode> [<run> ...]
# Modes:
#   probe             validation/R/probe_decontx.R (P1-P4); no run
#   direct            validation/R/reference_decontx.R with the base object's clusters as z, and the chain
#   own               validation/R/reference_decontx.R with z = NULL (decontX's own clustering), no chain
#   instrumented      validation/R/instrumented_decontx.R with z
#   instrumented-own  validation/R/instrumented_decontx.R with z = NULL
#   direct-nobg       validation/R/reference_decontx.R with z and background = NULL (decontX's default), no chain
#                     (M35: the reference for scrust decontx without --raw; the workflow always passes the raw matrix)
#   instrumented-nobg validation/R/instrumented_decontx.R with z and background = NULL (M35)
#   own-kmeans        validation/R/reference_decontx.R with z = NULL and dbscanEps = 1e-6, no chain (M38: every cell
#                     is DBSCAN's noise, so decontX falls back to kmeans, which stops on the sparse logcounts with
#                     "argument is not a matrix"; the job fails, and its log is the reference)
#   umap-cost         validation/R/umap_cost_decontx.R: the time and memory of decontX's UMAP within the call
#   export            validation/R/export_decontx.R on the run's saved .rds and its base object's (tier T: the
#                     pipeline's tests/reference_outputs/, which git tracks; P and F: the rerun's results/)
# Runs: validation/decontx_datasets.tsv (T, P), then validation/decontx_panel.tsv (the 60). Paths not starting
# with / are relative to the pipeline repo, which is only read.
# Profiles (A5b): portable = OPENBLAS_CORETYPE=Haswell (env.sh's default); production = OPENBLAS_CORETYPE=auto
# on Sapphire Rapids. The job checks the kernel OpenBLAS reports and stops if it is not the profile's.
# Output: data/decontx/<run>/runs/<mode>-<profile>-c<cpus>/ (probe: data/decontx/probes/<profile>/, export:
# data/decontx/<run>/export/), written to a .partial directory first and renamed when complete; an existing
# directory is never overwritten. /usr/bin/time -v goes to time_v.txt.
#
#SBATCH --job-name=scrust-m33-dx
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
    probe|direct|own|instrumented|instrumented-own|direct-nobg|instrumented-nobg|own-kmeans|umap-cost|export) ;;
    *) echo "mode must be probe, direct, own, instrumented, instrumented-own, direct-nobg, instrumented-nobg, own-kmeans, umap-cost or export" >&2; exit 2 ;;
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
    out=data/decontx/probes/$profile
    start_run "$out"
    "${RSCRIPT[@]}" validation/R/probe_decontx.R --out "$partial"
    mv "$partial" "$out"
    exit 0
fi

for run in "$@"; do
    # run, tier, arm, sample, filtered, raw, base, saved: the first eight columns of both tables
    row=$(awk -F'\t' -v o="$run" 'NR > 1 && $1 == o { print $5 "\t" $6 "\t" $7 "\t" $8 }' validation/decontx_datasets.tsv)
    [ -n "$row" ] || row=$(awk -F'\t' -v o="$run" 'NR > 1 && $1 == o { print $5 "\t" $6 "\t" $7 "\t" $8 }' validation/decontx_panel.tsv)
    [ -n "$row" ] || { echo "unknown run $run" >&2; exit 2; }
    filtered=$(abs "$(cut -f1 <<< "$row")"); raw=$(abs "$(cut -f2 <<< "$row")")
    base=$(abs "$(cut -f3 <<< "$row")"); saved=$(cut -f4 <<< "$row")
    dir=data/decontx/$run
    case $mode in
        direct|own|instrumented|instrumented-own|direct-nobg|instrumented-nobg|own-kmeans|umap-cost)
            out=$dir/runs/$mode-$profile-c$cpus
            start_run "$out"
            case $mode in
                direct) script=validation/R/reference_decontx.R; extra=(--z given --cluster yes) ;;
                own) script=validation/R/reference_decontx.R; extra=(--z own --cluster no) ;;
                instrumented) script=validation/R/instrumented_decontx.R; extra=(--z given) ;;
                instrumented-own) script=validation/R/instrumented_decontx.R; extra=(--z own) ;;
                direct-nobg) script=validation/R/reference_decontx.R; extra=(--z given --background none --cluster no) ;;
                instrumented-nobg) script=validation/R/instrumented_decontx.R; extra=(--z given --background none) ;;
                own-kmeans) script=validation/R/reference_decontx.R; extra=(--z own --dbscan_eps 1e-6 --cluster no) ;;
                umap-cost) script=validation/R/umap_cost_decontx.R; extra=() ;;
            esac
            echo "== $run $mode $profile c$cpus -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" "$script" --run "$run" --filtered "$filtered" \
                --raw "$raw" --base "$base" --out "$partial" ${extra[@]+"${extra[@]}"}
            mv "$partial" "$out"
            ;;
        export)
            case $saved in tests/reference_outputs/*|results/decontx_raw/*) ;; *) echo "refusing to read $saved" >&2; exit 2 ;; esac
            out=$dir/export
            start_run "$out"
            echo "== $run export -> $out"
            /usr/bin/time -v -o "$partial/time_v.txt" "${RSCRIPT[@]}" validation/R/export_decontx.R \
                --run "$run" --saved "$PIPE/$saved" --base "$base" --filtered "$filtered" --out "$partial"
            mv "$partial" "$out"
            ;;
    esac
done
