#!/bin/bash
# Milestone M39 (docs/PLAN.md F4 "Full panel", F5, F6): `scrust decontx --cluster --cluster-export` on each of the 60
# outputs of the workflow's rerun of 2026-12-03 (validation/decontx_panel.tsv), the filtered and raw matrices read in
# place with the base object's labels (M33's export/base/labels.tsv), in the production profile on the CPU type every
# rerun job ran on (Sapphire Rapids, OpenBLAS's own kernel). R is not re-run. Three routes, each in a working
# directory of its own with the same relative paths:
#   inprocess/  scrust decontx --counts <filtered> --clusters <base labels> --raw <raw> --out run --cluster
#               --cluster-export: the rule in one process
#   two/        scrust decontx (the same, without --cluster), then scrust cluster --counts run/decontaminated
#               --preset workflow --percent-mt --export --out run/decontaminated_clusters
#   fly/        scrust decontx --counts <filtered> --raw <raw> --out run: clustering on the fly (source (b), the
#               command's default)
# The checks, each into checks/<name>.json or printed:
#   saved      inprocess/run/decontaminated against the saved object's RNA counts (M33's export/input/; scrust
#              validate decontx --saved): barcodes, row names, every entry
#   a_files    inprocess/run against two/run, byte for byte, the summaries' timings, command line and cluster
#              section aside
#   b_saved    the clustering against the saved object (export/saved/): labels, levels, silhouette widths, purities,
#              the RNA and SCT columns, and the numbers FindClusters logged in the job (validation/clustering_panel.tsv)
#   f_base     fly/run/clusters/'s labels against the base object's (export/base/labels.tsv)
#   f_decontx  fly/run's decontX files against inprocess/run's, byte for byte
#   manifests  scrust validate manifest on inprocess/run, two/run/decontaminated_clusters and fly/run
# Memory and time: /usr/bin/time -v of every run (time_*.txt), for the summary against the workflow's job.
#
# One array task per run (task i: the table's data row i). From the repository's top directory, with a pinned copy
# of the binary:
#   SCRUST_BIN=<copy> sbatch --array=1-60 validation/slurm/m39_panel.sbatch
# Output, never overwritten: data/decontx/m39/panel/<run>/ (written as <run>.partial.<job> first). Exit status 1
# unless every check holds.
#
#SBATCH --job-name=scrust-m39-panel
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=0-02:00:00
#SBATCH --output=data/decontx/logs/m39/%x-%A_%a.log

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

panel=validation/decontx_panel.tsv
i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-60}
col() { awk -F'\t' -v i="$i" -v c="$1" 'NR == 1 { for (k = 1; k <= NF; k++) n[$k] = k } NR == i + 1 { print $(n[c]) }' "$panel"; }
run=$(col run)
[ -n "$run" ] || { echo "$panel has no data row $i" >&2; exit 2; }
filtered=$(col filtered)
# the emptyDrops arm's filtered matrices are the rerun's <sample>_emptydrops_filtered_matrix/, named relative to the
# pipeline's checkout (read in place, never written)
case $filtered in /*) ;; *) filtered=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/$filtered ;; esac
raw=$(col raw)
dx=$root/data/decontx/$run/export
base=$dx/base/labels.tsv
for f in "$filtered/matrix.mtx.gz" "$raw/matrix.mtx.gz" "$base" "$dx/input/matrix.mtx.gz" "$dx/saved/metadata.tsv"; do
    [ -f "$f" ] || { echo "$run: no $f" >&2; exit 1; }
done
core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
[ "$core" = SapphireRapids ] || { echo "$run: the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2; exit 1; }
out=$root/data/decontx/m39/panel/$run
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{inprocess,two,fly,checks}
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== task $i: $run on $(hostname -s) (OpenBLAS $core), $threads threads"

step() {
    local name=$1 dir=$2
    shift 2
    if ! (cd "$dir" && /usr/bin/time -v -o "$tmp/time_$name.txt" "$bin" "$@" 2> "$tmp/stderr_$name.txt"); then
        cat "$tmp/stderr_$name.txt" >&2
        echo "$run: step $name failed; partial output left in $tmp" >&2
        exit 1
    fi
    tail -n 1 "$tmp/stderr_$name.txt"
}
given=(decontx --counts "$filtered" --clusters "$base" --raw "$raw" --out run --threads "$threads")
step inprocess "$tmp/inprocess" "${given[@]}" --cluster --cluster-export
step two_decontx "$tmp/two" "${given[@]}"
step two_cluster "$tmp/two" cluster --counts run/decontaminated --preset workflow --percent-mt --export \
    --out run/decontaminated_clusters --threads "$threads"
step fly "$tmp/fly" decontx --counts "$filtered" --raw "$raw" --out run --threads "$threads"

status=0
check() {
    local name=$1
    shift
    echo "-- $name"
    if "$@"; then echo "$name: identical"; else echo "$name: DIFFERS" >&2; status=1; fi
}
check saved "$bin" validate decontx --candidate "$tmp/inprocess/run" --saved "$dx/input" --json "$tmp/checks/saved.json"
check a_files $py "$root/validation/python/compare_runs.py" "$tmp/two/run" "$tmp/inprocess/run" --ignore summary.json:run \
    --ignore summary.json:files --ignore summary.json:result.cluster --json "$tmp/checks/a_files.json"
check b_saved $py "$root/validation/python/compare_saved_clustering.py" "$tmp/inprocess/run/decontaminated_clusters" "$dx/saved" \
    --panel "$root/validation/clustering_panel.tsv" --object "decontx_raw_$run" --json "$tmp/checks/b_saved.json"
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
same_decontx() {
    local f
    for f in contamination.tsv phi.tsv.gz eta.tsv.gz loglik.txt decontaminated_unrounded/matrix.mtx.gz decontaminated_unrounded/barcodes.tsv.gz \
             decontaminated_unrounded/features.tsv.gz decontaminated/matrix.mtx.gz decontaminated/barcodes.tsv.gz decontaminated/features.tsv.gz; do
        cmp -s "$tmp/fly/run/$f" "$tmp/inprocess/run/$f" || { echo "$f differs"; return 1; }
    done
}
check f_decontx same_decontx
manifests() {
    "$bin" validate manifest --dir "$tmp/inprocess/run" && "$bin" validate manifest --dir "$tmp/two/run/decontaminated_clusters" \
        && "$bin" validate manifest --dir "$tmp/fly/run"
}
check manifests manifests

mv "$tmp" "$out"
echo "status: $run $([ $status -eq 0 ] && echo PASS || echo FAIL)"
exit $status
