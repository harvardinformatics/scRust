#!/bin/bash
# Milestone M46 (docs/PLAN.md G4 "Full panel", G5, G6): scrust-soupx --cluster --cluster-export on each of the 60
# outputs of the workflow's rerun of 2026-12-03 (validation/soupx_panel.tsv), the filtered and raw matrices read in
# place with the base object's labels (M33's export/base/labels.tsv), in the production profile on the CPU type every
# rerun job ran on (Sapphire Rapids, OpenBLAS's own kernel). R is not re-run. Three routes, each in a working
# directory of its own with the same relative paths (scrust-soupx runs scrust cluster as a separate program, licence
# route (a)):
#   inprocess/  scrust-soupx --counts <filtered> --clusters <base labels> --raw <raw> --out run --cluster
#               --cluster-export: the rule in one command
#   two/        scrust-soupx (the same, without --cluster), then scrust cluster --counts run/corrected --preset
#               workflow --percent-mt --export --out run/corrected_clusters
#   fly/        scrust-soupx --counts <filtered> --raw <raw> --out run: clustering on the fly (without --clusters)
# The checks, each into checks/<name>.json or printed:
#   saved      inprocess/run/corrected against the saved object's RNA counts (data/soupx/<run>/export/input/;
#              scrust-soupx validate --saved): barcodes, features, every entry
#   a_files    inprocess/run against two/run, byte for byte, the summaries' timings, command line, manifest and
#              result.corrected_clusters aside
#   a_nested   inprocess/run/corrected_clusters against two/run/corrected_clusters, the summaries' timings aside
#   b_saved    the clustering against the saved object (export/saved/): labels, levels, silhouette widths, purities,
#              the RNA and SCT columns, and the numbers FindClusters logged in the job (validation/clustering_panel.tsv)
#   f_base     fly/run/clusters/'s labels against the base object's (export/base/labels.tsv)
#   f_soupx    fly/run's SoupX files against inprocess/run's, byte for byte
#   manifests  scrust validate manifest on inprocess/run, two/run/corrected_clusters and fly/run
# Memory and time: /usr/bin/time -v of every run (time_*.txt), for the summary against the workflow's job.
#
# One array task per run (task i: the table's data row i). From the repository's top directory, with pinned copies
# of the two binaries:
#   SCRUST_SOUPX_BIN=<copy> SCRUST_BIN=<copy> sbatch --array=1-60 validation/slurm/m46_panel.sbatch
# Output, never overwritten: data/soupx/m46/panel/<run>/ (written as <run>.partial.<job> first). Exit status 1
# unless every check holds.
#
#SBATCH --job-name=scrust-m46-panel
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=0-02:00:00
#SBATCH --output=data/soupx/logs/m46/%x-%A_%a.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
export OPENBLAS_CORETYPE=auto
source ./env.sh
export PYTHONNOUSERSITE=1
py="$root/.envs/loaders-py/bin/python -I"

soupx=$(realpath "${SCRUST_SOUPX_BIN:?set SCRUST_SOUPX_BIN to the pinned scrust-soupx}")
bin=$(realpath "${SCRUST_BIN:?set SCRUST_BIN to the pinned scrust}")
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS" \
     "$(rustc --version) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
echo "scrust-soupx=$soupx sha256=$(sha256sum "$soupx" | cut -c1-16); scrust=$bin sha256=$(sha256sum "$bin" | cut -c1-16) $("$bin" --version)"
threads=${SLURM_CPUS_PER_TASK:-1}

panel=validation/soupx_panel.tsv
i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-60}
col() { awk -F'\t' -v i="$i" -v c="$1" 'NR == 1 { for (k = 1; k <= NF; k++) n[$k] = k } NR == i + 1 { print $(n[c]) }' "$panel"; }
run=$(col run)
[ -n "$run" ] || { echo "$panel has no data row $i" >&2; exit 2; }
# the emptyDrops arm's filtered matrices are named relative to the pipeline's checkout (read in place, never written)
PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
abs() { case $1 in /*) echo "$1" ;; *) echo "$PIPE/$1" ;; esac; }
filtered=$(abs "$(col filtered)")
raw=$(abs "$(col raw)")
sx=$root/data/soupx/$run/export
base=$root/data/decontx/$run/export/base/labels.tsv
for f in "$filtered/matrix.mtx.gz" "$raw/matrix.mtx.gz" "$base" "$sx/input/matrix.mtx.gz" "$sx/saved/metadata.tsv"; do
    [ -f "$f" ] || { echo "$run: no $f" >&2; exit 1; }
done
core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
[ "$core" = SapphireRapids ] || { echo "$run: the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2; exit 1; }
out=$root/data/soupx/m46/panel/$run
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{inprocess,two,fly,checks}
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== task $i: $run on $(hostname -s) (OpenBLAS $core), $threads threads"

step() {
    local name=$1 dir=$2 prog=$3
    shift 3
    if ! (cd "$dir" && /usr/bin/time -v -o "$tmp/time_$name.txt" "$prog" "$@" 2> "$tmp/stderr_$name.txt"); then
        cat "$tmp/stderr_$name.txt" >&2
        echo "$run: step $name failed; partial output left in $tmp" >&2
        exit 1
    fi
    tail -n 1 "$tmp/stderr_$name.txt"
}
given=(--counts "$filtered" --clusters "$base" --raw "$raw" --out run --threads "$threads")
step inprocess "$tmp/inprocess" "$soupx" "${given[@]}" --scrust "$bin" --cluster --cluster-export
step two_soupx "$tmp/two" "$soupx" "${given[@]}"
step two_cluster "$tmp/two" "$bin" cluster --counts run/corrected --preset workflow --percent-mt --export \
    --out run/corrected_clusters --threads "$threads"
step fly "$tmp/fly" "$soupx" --counts "$filtered" --raw "$raw" --out run --threads "$threads" --scrust "$bin"

status=0
check() {
    local name=$1
    shift
    echo "-- $name"
    if "$@"; then echo "$name: identical"; else echo "$name: DIFFERS" >&2; status=1; fi
}
saved_counts() { "$soupx" validate --out "$tmp/inprocess/run" --saved "$sx/input" > "$tmp/checks/saved.json"; head -n 2 "$tmp/checks/saved.json" | tail -n 1; }
check saved saved_counts
check a_files $py "$root/validation/python/compare_runs.py" "$tmp/two/run" "$tmp/inprocess/run" --ignore summary.json:run \
    --ignore summary.json:files --ignore summary.json:result.corrected_clusters --ignore summary.json:result.clusters \
    --json "$tmp/checks/a_files.json"
check a_nested $py "$root/validation/python/compare_runs.py" "$tmp/two/run/corrected_clusters" "$tmp/inprocess/run/corrected_clusters" \
    --json "$tmp/checks/a_nested.json"
check b_saved $py "$root/validation/python/compare_saved_clustering.py" "$tmp/inprocess/run/corrected_clusters" "$sx/saved" \
    --panel "$root/validation/clustering_panel.tsv" --object "soupx_$run" --json "$tmp/checks/b_saved.json"
base_labels() {
    $py - "$tmp/fly/run/clusters/seurat_clusters.tsv" "$base" <<'PY'
import sys
rows = lambda p: [tuple(l.rstrip("\n").split("\t")[:2]) for l in open(p).readlines()[1:]]
a, b = rows(sys.argv[1]), rows(sys.argv[2])
n = sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
print(f"clusters/ against the base labels: {len(a)} and {len(b)} cells, {n} differ")
sys.exit(n != 0)
PY
}
check f_base base_labels
same_soupx() {
    local f
    for f in soup_profile.tsv markers.tsv estimates.tsv posterior.tsv metadata.tsv corrected_unrounded/matrix.mtx.gz corrected_unrounded/barcodes.tsv.gz \
             corrected_unrounded/features.tsv.gz corrected/matrix.mtx.gz corrected/barcodes.tsv.gz corrected/features.tsv.gz; do
        cmp -s "$tmp/fly/run/$f" "$tmp/inprocess/run/$f" || { echo "$f differs"; return 1; }
    done
    echo "SoupX's files: clustered on the fly = given the base labels"
}
check f_soupx same_soupx
manifests() {
    "$bin" validate manifest --dir "$tmp/inprocess/run" && "$bin" validate manifest --dir "$tmp/two/run/corrected_clusters" \
        && "$bin" validate manifest --dir "$tmp/fly/run"
}
check manifests manifests

mv "$tmp" "$out"
echo "status: $run $([ $status -eq 0 ] && echo PASS || echo FAIL)"
exit $status
