#!/bin/bash
# Milestone M45 (docs/PLAN.md G3, G5, G6): scrust-soupx's clustering chain on tiers T and P, in one profile
# (portable: OPENBLAS_CORETYPE=Haswell; production: OpenBLAS's own kernel on Sapphire Rapids, as the saved objects
# were made). The chain is scrust cluster, run by scrust-soupx as a separate program (licence route (a)). The
# checks, as M36's for scrust decontx:
#  (a) --cluster gives the two-command route's files (scrust-soupx --clusters, then scrust cluster --counts
#      <out>/corrected --preset workflow --percent-mt [--export]), each route in a working directory of its own
#      with the same relative paths; the summaries apart from the timings, the command line, the parent's manifest
#      and its result's corrected_clusters (which the two-command route has not); every manifest checks;
#  (f) clustering on the fly (no --clusters): SoupX's files are those of the run given the base labels, and
#      clusters/ is scrust cluster --counts <counts> --preset workflow --percent-mt --stats none's output;
#  (r) corrected_clusters/ (with the export) against M41's direct R run of the same profile
#      (data/soupx/<run>/runs/direct-<profile>-c1/cluster/): the labels and levels, silhouette widths, purities,
#      the RNA (percent.mt included) and SCT columns;
#  (b) against the saved object (data/soupx/<run>/export/saved/): the same, and on P the numbers the workflow's job
#      logged (validation/clustering_panel.tsv, soupx_<run>); and clusters/'s labels against the base object's
#      (data/decontx/<run>/export/base/labels.tsv, M33's): identical in the production profile (Part C's floor in
#      the portable one);
#  memory: each run's peak RSS (scrust-soupx's own, and scrust cluster's from its summary) in checks/memory.tsv.
#
#   SCRUST_SOUPX_BIN=<pinned scrust-soupx> SCRUST_BIN=<pinned scrust> \
#     sbatch --array=1-10 validation/slurm/m45_cluster.sbatch portable|production
#
# Tasks follow validation/soupx_datasets.tsv: 1-2 tier T, 3-10 tier P. Output, never overwritten:
# data/soupx/m45/<profile>/<run>/: the routes' directories (fly/, fly_export/, two/, two_export/, two_fly/),
# checks/*.json, checks/memory.tsv, time_*.txt, stderr_*.txt, fingerprint.json. Exit status 1 unless (a), (f) and
# (r) hold, and in the production profile (b) entirely.
#
#SBATCH --job-name=scrust-m45-cluster
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=0-04:00:00
#SBATCH --output=data/soupx/logs/m45/%x-%A_%a.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
[ $# -eq 1 ] || { echo "usage: m45_cluster.sbatch portable|production" >&2; exit 2; }
profile=$1
case $profile in
    portable) ;;
    production) export OPENBLAS_CORETYPE=auto ;;
    *) echo "profile: portable or production, not '$profile'" >&2; exit 2 ;;
esac
source ./env.sh
export PYTHONNOUSERSITE=1
py="$root/.envs/loaders-py/bin/python -I"

soupx=$(realpath "${SCRUST_SOUPX_BIN:?set SCRUST_SOUPX_BIN to the pinned scrust-soupx}")
bin=$(realpath "${SCRUST_BIN:?set SCRUST_BIN to the pinned scrust}")
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS $(rustc --version)"
echo "scrust-soupx=$soupx sha256=$(sha256sum "$soupx" | cut -c1-16); scrust=$bin sha256=$(sha256sum "$bin" | cut -c1-16)"
threads=${SLURM_CPUS_PER_TASK:-1}

i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-10}
PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
row=$(awk -F'\t' -v n="$i" 'NR == n + 1 { print $1 "\t" $5 "\t" $6 }' validation/soupx_datasets.tsv)
run=$(cut -f1 <<< "$row")
[ -n "$run" ] || { echo "no task $i" >&2; exit 2; }
abs() { case $1 in /*) echo "$1" ;; *) echo "$PIPE/$1" ;; esac; }
filtered=$(abs "$(cut -f2 <<< "$row")"); raw=$(abs "$(cut -f3 <<< "$row")")
tier=$([ "${run%_test}" != "$run" ] && echo T || echo P)
rref=$root/data/soupx/$run/runs/direct-$profile-c1/cluster
saved=$root/data/soupx/$run/export/saved
base=$root/data/decontx/$run/export/base/labels.tsv
for f in "$saved/metadata.tsv" "$rref/metadata.tsv" "$base"; do
    [ -f "$f" ] || { echo "$run: no $f" >&2; exit 1; }
done

core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
if [ "$profile" = production ] && [ "$core" != SapphireRapids ]; then
    echo "$run: the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2
    exit 1
fi
out=$root/data/soupx/m45/$profile/$run
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{fly,fly_export,two,two_export,two_fly,checks}
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== task $i: $run (tier $tier) on $(hostname -s), $profile profile (OpenBLAS $core), $threads threads"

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
common=(--counts "$filtered" --raw "$raw" --out run --threads "$threads" --scrust "$bin")
step fly "$tmp/fly" "$soupx" "${common[@]}" --cluster
step fly_export "$tmp/fly_export" "$soupx" "${common[@]}" --cluster --cluster-export
step two_soupx "$tmp/two" "$soupx" --counts "$filtered" --raw "$raw" --clusters "$base" --out run --threads "$threads"
step two_cluster "$tmp/two" "$bin" cluster --counts run/corrected --out run/corrected_clusters --preset workflow --percent-mt --threads "$threads"
mkdir -p "$tmp/two_export/run"
for f in "$tmp"/two/run/*; do
    [ "$(basename "$f")" = corrected_clusters ] || cp -r "$f" "$tmp/two_export/run/"
done
step two_cluster_export "$tmp/two_export" "$bin" cluster --counts run/corrected --out run/corrected_clusters --preset workflow --percent-mt --export --threads "$threads"
step two_fly "$tmp/two_fly" "$bin" cluster --counts "$filtered" --out run/clusters --preset workflow --percent-mt --stats none --threads "$threads"

status=0 bstatus=0
cmp_runs() { $py "$root/validation/python/compare_runs.py" "$@"; }
saved_cmp() { $py "$root/validation/python/compare_saved_clustering.py" "$@"; }
check() {
    local name=$1 kind=$2
    shift 2
    echo "-- $name"
    if "$@"; then
        echo "$name: identical"
    else
        echo "$name: DIFFERS" >&2
        if [ "$kind" = b ]; then bstatus=1; else status=1; fi
    fi
}
# (a): the parent's manifest and result.corrected_clusters exist only in process; the nested summaries are compared
# as JSON apart from their timings
parent_ignores=(--ignore summary.json:run --ignore summary.json:files --ignore summary.json:result.corrected_clusters --ignore summary.json:result.clusters)
check a_files a cmp_runs "$tmp/two/run" "$tmp/fly/run" --only-right clusters "${parent_ignores[@]}" --json "$tmp/checks/a_files.json"
check a_export a cmp_runs "$tmp/two_export/run" "$tmp/fly_export/run" --only-right clusters "${parent_ignores[@]}" --json "$tmp/checks/a_export.json"
check a_nested a cmp_runs "$tmp/two/run/corrected_clusters" "$tmp/fly/run/corrected_clusters" --json "$tmp/checks/a_nested.json"
check a_nested_export a cmp_runs "$tmp/two_export/run/corrected_clusters" "$tmp/fly_export/run/corrected_clusters" --json "$tmp/checks/a_nested_export.json"
check f_clusters a cmp_runs "$tmp/two_fly/run/clusters" "$tmp/fly/run/clusters" --json "$tmp/checks/f_clusters.json"
same_soupx() {
    local f r
    for r in fly fly_export; do
        for f in soup_profile.tsv markers.tsv estimates.tsv posterior.tsv metadata.tsv corrected_unrounded/matrix.mtx.gz corrected_unrounded/barcodes.tsv.gz \
                 corrected_unrounded/features.tsv.gz corrected/matrix.mtx.gz corrected/barcodes.tsv.gz corrected/features.tsv.gz; do
            cmp -s "$tmp/$r/run/$f" "$tmp/two/run/$f" || { echo "$r: $f differs"; return 1; }
        done
    done
    echo "SoupX's files: clustered on the fly = given the base labels"
}
check f_soupx a same_soupx
manifests() { local d; for d in fly fly_export; do "$bin" validate manifest --dir "$tmp/$d/run" || return 1; done; "$bin" validate manifest --dir "$tmp/two/run/corrected_clusters"; }
check manifests a manifests
check r_cluster a saved_cmp "$tmp/fly_export/run/corrected_clusters" "$rref" --json "$tmp/checks/r_cluster.json"
logged=()
[ "$tier" = P ] && logged=(--panel "$root/validation/clustering_panel.tsv" --object "soupx_$run")
check b_saved b saved_cmp "$tmp/fly_export/run/corrected_clusters" "$saved" "${logged[@]}" --json "$tmp/checks/b_saved.json"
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
check b_base b base_labels

rss() { sed -n 's/^\s*Maximum resident set size (kbytes): //p' "$1"; }
nested_rss() { $py -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"]["peak_rss_kib"])' "$1"; }
{
    printf 'run\tprofile\tfly_kib\tfly_soupx_kib\tfly_clusters_kib\tfly_corrected_clusters_kib\tfly_export_kib\ttwo_soupx_kib\ttwo_cluster_kib\ttwo_cluster_export_kib\ttwo_fly_kib\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$run" "$profile" "$(rss "$tmp/time_fly.txt")" \
        "$($py -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"]["peak_rss_kib"])' "$tmp/fly/run/summary.json")" \
        "$(nested_rss "$tmp/fly/run/clusters/summary.json")" "$(nested_rss "$tmp/fly/run/corrected_clusters/summary.json")" \
        "$(rss "$tmp/time_fly_export.txt")" "$(rss "$tmp/time_two_soupx.txt")" "$(rss "$tmp/time_two_cluster.txt")" \
        "$(rss "$tmp/time_two_cluster_export.txt")" "$(rss "$tmp/time_two_fly.txt")"
} > "$tmp/checks/memory.tsv"
cat "$tmp/checks/memory.tsv"

mv "$tmp" "$out"
echo "status: (a), (f), (r) $([ $status -eq 0 ] && echo identical || echo DIFFER); against the saved and base objects $([ $bstatus -eq 0 ] && echo identical || echo "differs ($profile profile)")"
[ "$profile" = production ] && [ $bstatus -ne 0 ] && status=1
exit $status
