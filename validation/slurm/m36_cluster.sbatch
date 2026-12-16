#!/bin/bash
# Milestone M36 (docs/PLAN.md F3, F5, F6): scrust decontx's clustering chain on tier T and the six tier-P runs, in one
# profile (portable: OPENBLAS_CORETYPE=Haswell; production: OpenBLAS's own kernel on Sapphire Rapids, as the saved
# objects were made). The checks, as M31's for scrust emptydrops --cluster:
#  (a) --cluster in process gives the two-command route's files (scrust decontx, then scrust cluster --counts
#      <out>/decontaminated --preset workflow --percent-mt [--export]), byte for byte apart from the timings and the
#      command line in summary.json, each route in a working directory of its own with the same relative paths;
#      every manifest checks;
#  (f) clustering on the fly (no --clusters): decontX's files are those of the run given the base labels, and each
#      file of clusters/ (the labels and metadata, as scrust doubletfinder's clusters/) but its summary.json is the
#      same file of scrust cluster --counts <counts> --preset workflow --percent-mt --stats none's output;
#  (r) decontaminated_clusters/ against M33's direct R run of the same profile
#      (data/decontx/<run>/runs/direct-<profile>-c1/cluster/): the labels and levels, silhouette widths, purities,
#      the RNA (percent.mt included) and SCT columns;
#  (b) against the saved object (data/decontx/<run>/export/saved/): the same, and on P the numbers the workflow's
#      job logged (validation/clustering_panel.tsv); and clusters/'s labels against the base object's
#      (export/base/labels.tsv): identical in the production profile (Part C's floor in the portable one);
#  memory: each in-process run's peak RSS against its steps' (checks/memory.tsv).
#
#   sbatch --array=1-8 validation/slurm/m36_cluster.sbatch portable|production
#
# Tasks 1-2: tier T (tenx_test, emptydrops_test); 3-8: tier P. Output, never overwritten:
# data/decontx/m36/<profile>/<run>/: the routes' directories (inprocess/, inprocess_export/, two/, two_export/,
# fly/, two_fly/), checks/*.json, checks/memory.tsv, time_*.txt, stderr_*.txt, fingerprint.json. Exit status 1
# unless (a), (f) and (r) hold, and in the production profile (b) entirely.
#
#SBATCH --job-name=scrust-m36-cluster
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=0-04:00:00
#SBATCH --output=data/decontx/logs/m36/%x-%A_%a.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
[ $# -eq 1 ] || { echo "usage: m36_cluster.sbatch portable|production" >&2; exit 2; }
profile=$1
case $profile in
    portable) ;;
    production) export OPENBLAS_CORETYPE=auto ;;
    *) echo "profile: portable or production, not '$profile'" >&2; exit 2 ;;
esac
source ./env.sh
export PYTHONNOUSERSITE=1
py="$root/.envs/loaders-py/bin/python -I"

echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS" \
     "$(rustc --version) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown) dirty=$(git status --porcelain | wc -l)"
bin=$(realpath "${SCRUST_BIN:-target/release/scrust}")
[ -x "$bin" ] || { echo "no $bin" >&2; exit 1; }
echo "binary=$bin sha256=$(sha256sum "$bin" | cut -c1-16) $("$bin" --version)"
threads=${SLURM_CPUS_PER_TASK:-1}

RUNS=(tenx_test emptydrops_test tenx_SRR18256555 emptydrops_10xmousebrain emptydrops_sscovelli tenx_amellifera tenx_ghirsutum2 tenx_opatagonica)
i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-8}
run=${RUNS[$((i - 1))]:?no task $i}
tier=$([ "${run%_test}" != "$run" ] && echo T || echo P)
dx=$root/data/decontx/$run
rref=$dx/runs/direct-$profile-c1/cluster
saved=$dx/export/saved
base=$dx/export/base/labels.tsv
get() { $py -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"][sys.argv[2]])' "$dx/runs/direct-portable-c1/summary.json" "$1"; }
filtered=$(get filtered)
raw=$(get raw)
for f in "$saved/metadata.tsv" "$rref/metadata.tsv" "$base"; do
    [ -f "$f" ] || { echo "$run: no $f" >&2; exit 1; }
done

core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
if [ "$profile" = production ] && [ "$core" != SapphireRapids ]; then
    echo "$run: the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2
    exit 1
fi
out=$root/data/decontx/m36/$profile/$run
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{inprocess,inprocess_export,two,two_export,fly,two_fly,checks}
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== task $i: $run (tier $tier) on $(hostname -s), $profile profile (OpenBLAS $core), $threads threads"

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
step inprocess "$tmp/inprocess" "${given[@]}" --cluster
step inprocess_export "$tmp/inprocess_export" "${given[@]}" --cluster --cluster-export
step two_decontx "$tmp/two" "${given[@]}"
step two_cluster "$tmp/two" cluster --counts run/decontaminated --preset workflow --percent-mt --out run/decontaminated_clusters --threads "$threads"
mkdir -p "$tmp/two_export/run"
ln -s ../../two/run/decontaminated "$tmp/two_export/run/decontaminated"
step two_cluster_export "$tmp/two_export" cluster --counts run/decontaminated --preset workflow --percent-mt --export \
    --out run/decontaminated_clusters --threads "$threads"
step fly "$tmp/fly" decontx --counts "$filtered" --raw "$raw" --out run --threads "$threads"
step two_fly_cluster "$tmp/two_fly" cluster --counts "$filtered" --preset workflow --percent-mt --stats none --out run/clusters --threads "$threads"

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
check a_files a cmp_runs "$tmp/two/run" "$tmp/inprocess/run" --ignore summary.json:run --ignore summary.json:files \
    --ignore summary.json:result.cluster --json "$tmp/checks/a_files.json"
check a_export a cmp_runs "$tmp/two_export/run/decontaminated_clusters" "$tmp/inprocess_export/run/decontaminated_clusters" --json "$tmp/checks/a_export.json"
# clusters/ holds the labels and metadata only (as scrust doubletfinder's clusters/): each of its files but
# summary.json against the same file of the full scrust cluster run
fly_files() {
    local f n=0 bad=0
    for f in $(cd "$tmp/fly/run/clusters" && find . -type f ! -name summary.json | sort); do
        n=$((n + 1))
        cmp -s "$tmp/fly/run/clusters/$f" "$tmp/two_fly/run/clusters/$f" || { echo "differs: $f"; bad=$((bad + 1)); }
    done
    echo "clusters/: $n files against scrust cluster's, $bad differ"
    [ $n -gt 0 ] && [ $bad -eq 0 ]
}
check f_clusters a fly_files
same_decontx() {
    local f
    for f in contamination.tsv phi.tsv.gz eta.tsv.gz loglik.txt decontaminated_unrounded/matrix.mtx.gz decontaminated_unrounded/barcodes.tsv.gz \
             decontaminated_unrounded/features.tsv.gz decontaminated/matrix.mtx.gz decontaminated/barcodes.tsv.gz decontaminated/features.tsv.gz; do
        cmp -s "$tmp/fly/run/$f" "$tmp/two/run/$f" || { echo "$f differs"; return 1; }
    done
}
check f_decontx a same_decontx
manifests() { local d; for d in inprocess inprocess_export fly; do "$bin" validate manifest --dir "$tmp/$d/run" || return 1; done; }
check manifests a manifests
check r_cluster a saved_cmp "$tmp/inprocess_export/run/decontaminated_clusters" "$rref" --json "$tmp/checks/r_cluster.json"
logged=()
[ "$tier" = P ] && logged=(--panel "$root/validation/clustering_panel.tsv" --object "decontx_raw_$run")
check b_saved b saved_cmp "$tmp/inprocess_export/run/decontaminated_clusters" "$saved" "${logged[@]}" --json "$tmp/checks/b_saved.json"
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
{
    printf 'run\tprofile\tinprocess_kib\tinprocess_export_kib\ttwo_decontx_kib\ttwo_cluster_kib\ttwo_cluster_export_kib\tfly_kib\ttwo_fly_cluster_kib\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$run" "$profile" "$(rss "$tmp/time_inprocess.txt")" "$(rss "$tmp/time_inprocess_export.txt")" \
        "$(rss "$tmp/time_two_decontx.txt")" "$(rss "$tmp/time_two_cluster.txt")" "$(rss "$tmp/time_two_cluster_export.txt")" \
        "$(rss "$tmp/time_fly.txt")" "$(rss "$tmp/time_two_fly_cluster.txt")"
} > "$tmp/checks/memory.tsv"
cat "$tmp/checks/memory.tsv"

mv "$tmp" "$out"
echo "status: (a), (f), (r) $([ $status -eq 0 ] && echo identical || echo DIFFER); against the saved and base objects $([ $bstatus -eq 0 ] && echo identical || echo "differs ($profile profile)")"
[ "$profile" = production ] && [ $bstatus -ne 0 ] && status=1
exit $status
