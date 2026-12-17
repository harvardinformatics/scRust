#!/bin/bash
# Milestone M40 (I/O and housekeeping): M40's binary writes the same bytes as the binaries before it. On each
# tier-P run of the decontX and emptyDrops panels (validation/decontx_panel.tsv, validation/emptydrops_panel.tsv),
# the full panel's in-process route is run again, with the same arguments, in the production profile on the CPU
# type the panels ran on (Sapphire Rapids, OpenBLAS's own kernel):
#   decontx     scrust decontx --counts <filtered> --clusters <base labels> --raw <raw> --out run --cluster
#               --cluster-export (inprocess/), and clustering on the fly, scrust decontx --counts <filtered> --raw <raw>
#               --out run (fly/): against M39's data/decontx/m39/panel/<run>/{inprocess,fly}/run
#   emptydrops  scrust emptydrops --raw <raw> --out run --cluster --cluster-export --sample <sample> (inprocess/):
#               against M32's data/emptydrops/m32/panel/<sample>/inprocess/run
# Every file byte for byte (validation/python/compare_runs.py), the summaries as JSON with their timings
# (summary.json:run) and command lines aside; the manifests' digests of the nested summaries too
# (--nested-summaries: those files hold timings). M40 changed the gzip writer (scio::deflate, a pool of workers),
# %.17g's formatting, and the readers (a streamed gunzip; decontX's background summed as the raw matrix is read).
#
# One array task per tier-P run: TOOL=decontx tasks 3,14,18,29,40,55; TOOL=emptydrops tasks 3,10,12,14,25,29 (the
# tables' data rows). From the repository's top directory, with a pinned copy of the binary:
#   TOOL=decontx SCRUST_BIN=<copy> sbatch --array=3,14,18,29,40,55 validation/slurm/m40_bytes.sbatch
#   TOOL=emptydrops SCRUST_BIN=<copy> sbatch --array=3,10,12,14,25,29 validation/slurm/m40_bytes.sbatch
# Output, never overwritten: data/m40/bytes/<tool>/<run>/ (written as <run>.partial.<job> first; the large outputs
# are deleted once compared). Exit status 1 unless every file is the same.
#
#SBATCH --job-name=scrust-m40-bytes
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-02:00:00
#SBATCH --output=data/m40/logs/%x-%A_%a.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
export OPENBLAS_CORETYPE=auto
source ./env.sh
export PYTHONNOUSERSITE=1
py="$root/.envs/loaders-py/bin/python -I"

echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS" \
     "$(rustc --version) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
bin=$(realpath "${SCRUST_BIN:-target/release/scrust}")
[ -x "$bin" ] || { echo "no $bin" >&2; exit 1; }
echo "binary=$bin sha256=$(sha256sum "$bin" | cut -c1-16) $("$bin" --version)"
threads=${SLURM_CPUS_PER_TASK:-1}
core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
[ "$core" = SapphireRapids ] || { echo "the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2; exit 1; }

tool=${TOOL:?TOOL=decontx or TOOL=emptydrops}
i=${SLURM_ARRAY_TASK_ID:?submit as an array job}
case $tool in
decontx) panel=validation/decontx_panel.tsv ;;
emptydrops) panel=validation/emptydrops_panel.tsv ;;
*) echo "unknown TOOL $tool" >&2; exit 2 ;;
esac
col() { awk -F'\t' -v i="$i" -v c="$1" 'NR == 1 { for (k = 1; k <= NF; k++) n[$k] = k } NR == i + 1 { print $(n[c]) }' "$panel"; }
[ "$(col tier)" = P ] || { echo "$panel: data row $i is not tier P" >&2; exit 2; }

step() {
    local name=$1 dir=$2
    shift 2
    if ! (cd "$dir" && /usr/bin/time -v -o "$tmp/time_$name.txt" "$bin" "$@" 2> "$tmp/stderr_$name.txt"); then
        cat "$tmp/stderr_$name.txt" >&2
        echo "step $name failed; partial output left in $tmp" >&2
        exit 1
    fi
    tail -n 1 "$tmp/stderr_$name.txt"
}
status=0
same() {
    local name=$1 left=$2 right=$3
    echo "-- $name: $left against $right"
    if $py "$root/validation/python/compare_runs.py" "$left" "$right" --ignore '*:run' --nested-summaries --json "$tmp/checks/$name.json"; then
        echo "$name: identical"
    else
        echo "$name: DIFFERS" >&2
        status=1
    fi
}

if [ "$tool" = decontx ]; then
    run=$(col run)
    filtered=$(col filtered)
    case $filtered in /*) ;; *) filtered=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/$filtered ;; esac
    raw=$(col raw)
    base=$root/data/decontx/$run/export/base/labels.tsv
    ref=$root/data/decontx/m39/panel/$run
else
    run=$(col sample)
    raw=$(col raw)
    ref=$root/data/emptydrops/m32/panel/$run
fi
[ -d "$ref/inprocess/run" ] || { echo "$run: no $ref/inprocess/run" >&2; exit 1; }
out=$root/data/m40/bytes/$tool/$run
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{inprocess,fly,checks}
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== $tool task $i: $run on $(hostname -s) (OpenBLAS $core), $threads threads"

if [ "$tool" = decontx ]; then
    step inprocess "$tmp/inprocess" decontx --counts "$filtered" --clusters "$base" --raw "$raw" --out run --threads "$threads" \
        --cluster --cluster-export
    step fly "$tmp/fly" decontx --counts "$filtered" --raw "$raw" --out run --threads "$threads"
    same inprocess "$ref/inprocess/run" "$tmp/inprocess/run"
    same fly "$ref/fly/run" "$tmp/fly/run"
else
    rmdir "$tmp/fly"
    step inprocess "$tmp/inprocess" emptydrops --raw "$raw" --out run --cluster --cluster-export --sample "$run" --threads "$threads"
    same inprocess "$ref/inprocess/run" "$tmp/inprocess/run"
fi

# the compared outputs are M39's and M32's: keep the record, not a second copy of the matrices
find "$tmp" -type f \( -name '*.mtx.gz' -o -name '*.npy' \) -size +1M -delete
mv "$tmp" "$out"
echo "status: $tool $run $([ $status -eq 0 ] && echo PASS || echo FAIL)"
exit $status
