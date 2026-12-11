#!/bin/bash
# Milestone M31 (docs/PLAN.md E3, E5, E6): the called cells' clustering in process (scrust emptydrops --cluster) on
# tier T and the six tier-P objects, in one profile (portable: OPENBLAS_CORETYPE=Haswell, any node; production:
# OpenBLAS's own kernel on Sapphire Rapids, as the saved objects were made). The checks, as M24's for
# scrust scdblfinder --recluster:
#  (a) the in-process route's files equal the two-command route's (scrust emptydrops, then scrust cluster --counts
#      <out>/cells --preset workflow --percent-mt [--log-norm-counts --metadata <out>/cells_metadata.tsv --export]),
#      byte for byte, apart from the timings and the command line in summary.json; each route runs in a working
#      directory of its own with the same relative paths; and every manifest checks;
#  (r) against M27's direct R run of the same profile (data/emptydrops/<object>/runs/direct-<profile>-c1/cluster/):
#      the labels and levels, silhouette widths, purities, the RNA and SCT columns; and the object's own parts
#      (option A): nCount_originalexp, nFeature_originalexp, Sample, Barcode, sizeFactor, percent.mt and the RNA
#      data layer (scuttle's logcounts);
#  (b) against the saved object (export_emptydrops.R's saved/, data/emptydrops/<object>/export/saved/): the same,
#      and on P the numbers the rerun's job logged (validation/clustering_panel.tsv); option A's parts in both
#      profiles (no BLAS), the clustering's in the production profile (Part C's floor in the portable one);
#  memory: the in-process run's peak RSS against the two commands' (checks/memory.tsv).
#
#   sbatch --array=1-7 validation/slurm/m31_cluster.sbatch portable|production
#
# Task 1: tier T (test); 2-7: tier P. Output, never overwritten: data/emptydrops/m31/<profile>/<object>/: the routes'
# directories (inprocess/, inprocess_export/, two/, two_export/), checks/*.json, checks/memory.tsv, time_*.txt,
# stderr_*.txt, fingerprint.json. Exit status 1 unless (a) and (r) hold and option A's parts equal the saved
# object's, and in the production profile (b) entirely.
#
#SBATCH --job-name=scrust-m31-cluster
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=0-04:00:00
#SBATCH --output=data/emptydrops/logs/m31/%x-%A_%a.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
[ $# -eq 1 ] || { echo "usage: m31_cluster.sbatch portable|production" >&2; exit 2; }
profile=$1
case $profile in
    portable) ;;                              # env.sh's default kernel, Haswell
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

OBJECTS=(test SRR18256555 sc109 10xmousebrain sscovelli amellifera ghirsutum2)
i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-7}
obj=${OBJECTS[$((i - 1))]:?no task $i}
tier=$([ "$obj" = test ] && echo T || echo P)
runs=$root/data/emptydrops/$obj/runs
saved=$root/data/emptydrops/$obj/export/saved
rref=$runs/direct-$profile-c1/cluster
raw=$($py -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"]["raw"])' "$runs/direct-portable-c1/summary.json")
for f in "$saved/metadata_all.tsv" "$rref/metadata.tsv" "$raw/matrix.mtx.gz"; do
    [ -f "$f" ] || { echo "$obj: no $f" >&2; exit 1; }
done

core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
if [ "$profile" = production ] && [ "$core" != SapphireRapids ]; then
    echo "$obj: the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2
    exit 1
fi
out=$root/data/emptydrops/m31/$profile/$obj
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{inprocess,inprocess_export,two,two_export/run,checks}
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== task $i: $obj (tier $tier) on $(hostname -s), $profile profile (OpenBLAS $core), $threads threads"

run() {
    local name=$1 dir=$2
    shift 2
    if ! (cd "$dir" && /usr/bin/time -v -o "$tmp/time_$name.txt" "$bin" "$@" 2> "$tmp/stderr_$name.txt"); then
        cat "$tmp/stderr_$name.txt" >&2
        echo "$obj: run $name failed; partial output left in $tmp" >&2
        exit 1
    fi
    tail -n 1 "$tmp/stderr_$name.txt"
}
given=(--raw "$raw" --out run --threads "$threads")
run inprocess "$tmp/inprocess" emptydrops "${given[@]}" --cluster
run inprocess_export "$tmp/inprocess_export" emptydrops "${given[@]}" --cluster --cluster-export --sample "$obj"
run two_ed "$tmp/two" emptydrops "${given[@]}"
run two_cluster "$tmp/two" cluster --counts run/cells --preset workflow --percent-mt --out run/cells_clusters --threads "$threads"
# the export's second command reads the same cells/ (a link) and the in-process run's cells_metadata.tsv (a copy),
# at the same relative paths, in the order the in-process route records its command
ln -s ../../two/run/cells "$tmp/two_export/run/cells"
cp "$tmp/inprocess_export/run/cells_metadata.tsv" "$tmp/two_export/run/"
run two_cluster_export "$tmp/two_export" cluster --counts run/cells --preset workflow --percent-mt --log-norm-counts \
    --metadata run/cells_metadata.tsv --export --out run/cells_clusters --threads "$threads"

status=0 bstatus=0
cmp_runs() { $py "$root/validation/python/compare_runs.py" "$@"; }
saved_cmp() { $py "$root/validation/python/compare_saved_clustering.py" "$@"; }
object_cmp() { $py "$root/validation/python/compare_saved_object.py" "$@"; }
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
check a_export a cmp_runs "$tmp/two_export/run/cells_clusters" "$tmp/inprocess_export/run/cells_clusters" --json "$tmp/checks/a_export.json"
manifests() { "$bin" validate manifest --dir "$tmp/inprocess/run" && "$bin" validate manifest --dir "$tmp/inprocess_export/run"; }
check manifests a manifests
check r_cluster a saved_cmp "$tmp/inprocess_export/run/cells_clusters" "$rref" --json "$tmp/checks/r_cluster.json"
check r_object a object_cmp "$tmp/inprocess_export/run/cells_clusters" "$rref" --json "$tmp/checks/r_object.json"
check b_object a object_cmp "$tmp/inprocess_export/run/cells_clusters" "$saved" --json "$tmp/checks/b_object.json"
logged=()
[ "$tier" = P ] && logged=(--panel "$root/validation/clustering_panel.tsv" --object "filtered_seurat_emptydrops_$obj")
check b_saved b saved_cmp "$tmp/inprocess_export/run/cells_clusters" "$saved" "${logged[@]}" --json "$tmp/checks/b_saved.json"

# memory: peak RSS (KiB) of the in-process runs and of each command of the two-command route
rss() { sed -n 's/^\s*Maximum resident set size (kbytes): //p' "$1"; }
{
    printf 'object\tprofile\tinprocess_kib\tinprocess_export_kib\ttwo_emptydrops_kib\ttwo_cluster_kib\ttwo_cluster_export_kib\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$obj" "$profile" "$(rss "$tmp/time_inprocess.txt")" "$(rss "$tmp/time_inprocess_export.txt")" \
        "$(rss "$tmp/time_two_ed.txt")" "$(rss "$tmp/time_two_cluster.txt")" "$(rss "$tmp/time_two_cluster_export.txt")"
} > "$tmp/checks/memory.tsv"
cat "$tmp/checks/memory.tsv"

mv "$tmp" "$out"
echo "status: (a), (r), option A $([ $status -eq 0 ] && echo identical || echo DIFFER); against the saved objects $([ $bstatus -eq 0 ] && echo identical || echo "differs ($profile profile)")"
[ "$profile" = production ] && [ $bstatus -ne 0 ] && status=1
exit $status
