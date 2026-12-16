#!/bin/bash
# Milestone M37 (decontX's UMAP, X4): `scrust decontx --umap` on tier T and the six tier-P runs, in one profile
# (portable: OPENBLAS_CORETYPE=Haswell; production: OpenBLAS's own kernel on Sapphire Rapids), with the base objects'
# labels and the raw matrix, validated against M33's direct R run of the same profile
# (data/decontx/<run>/runs/direct-<profile>-c1/): every file (umap.tsv included: same kernel) and summary.json's
# result. The UMAP's PCA goes through OpenBLAS, so each profile is compared with R's run under its own kernel.
#
#   sbatch --array=1-8 validation/slurm/m37_tiers.sbatch portable|production
#
# Output, never overwritten: data/decontx/m37/<profile>/<run>/ (the run, validate.{json,txt}, time_v.txt,
# fingerprint.json). Exit status 1 unless the run and every check pass.
#
#SBATCH --job-name=scrust-m37-tiers
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-02:00:00
#SBATCH --output=data/decontx/logs/m37/%x-%A_%a.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
[ $# -eq 1 ] || { echo "usage: m37_tiers.sbatch portable|production" >&2; exit 2; }
profile=$1
case $profile in
    portable) expected=Haswell ;;
    production) export OPENBLAS_CORETYPE=auto; expected=SapphireRapids ;;
    *) echo "profile: portable or production, not '$profile'" >&2; exit 2 ;;
esac
source ./env.sh
export PYTHONNOUSERSITE=1
bin=$(realpath "${SCRUST_BIN:-target/release/scrust}")
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD) dirty=$(git status --porcelain | wc -l) binary sha256=$(sha256sum "$bin" | cut -c1-16)"
core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
[ "$core" = "$expected" ] || { echo "the $profile profile needs OpenBLAS kernel $expected; this node gives '$core'" >&2; exit 1; }
threads=${SLURM_CPUS_PER_TASK:-1}

RUNS=(tenx_test emptydrops_test tenx_SRR18256555 emptydrops_10xmousebrain emptydrops_sscovelli tenx_amellifera tenx_ghirsutum2 tenx_opatagonica)
i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-8}
run=${RUNS[$((i - 1))]:?no task $i}
dx=$root/data/decontx/$run
ref=$dx/runs/direct-$profile-c1
get() { python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"][sys.argv[2]])' "$ref/summary.json" "$1"; }
out=$root/data/decontx/m37/$profile/$run
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== task $i: $run, $profile profile (OpenBLAS $core), $threads threads"
/usr/bin/time -v -o "$tmp/time_v.txt" "$bin" decontx --counts "$(get filtered)" --clusters "$dx/export/base/labels.tsv" --raw "$(get raw)" \
    --umap --out "$tmp/run" --threads "$threads"
status=0
"$bin" validate decontx --reference "$ref" --candidate "$tmp/run" --json "$tmp/validate.json" > "$tmp/validate.txt" 2>&1 || status=1
"$bin" validate manifest --dir "$tmp/run" >> "$tmp/validate.txt" 2>&1 || status=1
grep -E "umap|pass|FAIL" "$tmp/validate.txt" || true
grep -E "Maximum resident|Elapsed" "$tmp/time_v.txt"
mv "$tmp" "$out"
exit $status
