#!/bin/bash
# Milestone M32 (docs/PLAN.md E4 "Full panel", E5, E6): `scrust emptydrops --cluster --cluster-export` on each of
# the 30 outputs of the workflow's rerun of 2026-12-03 (validation/emptydrops_panel.tsv), from the raw matrix read
# in place, in the production profile on the CPU type every rerun job ran on (Sapphire Rapids, OpenBLAS's own
# kernel). R is not re-run. Two routes, each in a working directory of its own with the same relative paths:
#   inprocess/  scrust emptydrops --raw <raw> --out run --cluster --cluster-export --sample <sample>: the rule in
#               one process
#   two/        scrust emptydrops --raw <raw> --out run, then scrust cluster --counts run/cells --preset workflow
#               --percent-mt --log-norm-counts --metadata run/cells_metadata.tsv --export --out run/cells_clusters
#               (cells_metadata.tsv copied from the in-process run, as m31_cluster.sbatch does)
# The checks, each into checks/<name>.json (and printed):
#   saved      inprocess/run against the saved <sample>_emptydrops_filtered_matrix/ (scrust validate emptydrops
#              --saved, read in place in the pipeline's checkout): the called barcodes, their counts, features.tsv
#   a_files    inprocess/run against two/run, byte for byte, the summaries' timings and command line aside
#   b_saved    the clustering against the saved object (M27's export, data/emptydrops/<sample>/export/saved/): labels,
#              levels, silhouette widths, purities, the RNA and SCT columns, and the numbers FindClusters logged in
#              the job (validation/clustering_panel.tsv)
#   b_object   option A against the saved object: nCount_originalexp, nFeature_originalexp, Sample, Barcode,
#              sizeFactor, percent.mt and the RNA data layer (scuttle's logcounts)
#   manifests  scrust validate manifest on inprocess/run (with its nested output) and on two/run/cells_clusters
# Memory and time: /usr/bin/time -v of every run (time_*.txt), for the summary against the workflow job.
#
# One array task per sample (task i: the table's data row i). From the repository's top directory, with a pinned
# copy of the binary:
#   SCRUST_BIN=<copy> sbatch --array=1-30 validation/slurm/m32_panel.sbatch
# Output, never overwritten: data/emptydrops/m32/panel/<sample>/ (written as <sample>.partial.<job> first).
# Exit status 1 unless every check holds.
#
#SBATCH --job-name=scrust-m32-panel
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=0-03:00:00
#SBATCH --output=data/emptydrops/logs/m32/%x-%A_%a.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
export OPENBLAS_CORETYPE=auto
source ./env.sh
export PYTHONNOUSERSITE=1
py="$root/.envs/loaders-py/bin/python -I"
PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing

echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' $(ldd --version | head -n 1)"
echo "OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-auto} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS" \
     "$(rustc --version) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
bin=$(realpath "${SCRUST_BIN:-target/release/scrust}")
[ -x "$bin" ] || { echo "no $bin" >&2; exit 1; }
echo "binary=$bin sha256=$(sha256sum "$bin" | cut -c1-16) $("$bin" --version)"
threads=${SLURM_CPUS_PER_TASK:-1}

panel=validation/emptydrops_panel.tsv
i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-30}
obj=$(awk -F'\t' -v i="$i" 'NR == i + 1 { print $1 }' "$panel")
[ -n "$obj" ] || { echo "$panel has no data row $i" >&2; exit 2; }
raw=$(awk -F'\t' -v i="$i" 'NR == i + 1 { print $3 }' "$panel")
saved_mtx=$PIPE/$(awk -F'\t' -v i="$i" 'NR == i + 1 { print $5 }' "$panel")
saved=$root/data/emptydrops/$obj/export/saved
for f in "$raw/matrix.mtx.gz" "$saved_mtx/matrix.mtx.gz" "$saved/metadata_all.tsv"; do
    [ -f "$f" ] || { echo "$obj: no $f" >&2; exit 1; }
done
core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
[ "$core" = SapphireRapids ] || { echo "$obj: the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2; exit 1; }
out=$root/data/emptydrops/m32/panel/$obj
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{inprocess,two/run,checks}
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== task $i: $obj on $(hostname -s) (OpenBLAS $core), $threads threads"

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
run inprocess "$tmp/inprocess" emptydrops "${given[@]}" --cluster --cluster-export --sample "$obj"
rmdir "$tmp/two/run"
run two_ed "$tmp/two" emptydrops "${given[@]}"
cp "$tmp/inprocess/run/cells_metadata.tsv" "$tmp/two/run/"
run two_cluster "$tmp/two" cluster --counts run/cells --preset workflow --percent-mt --log-norm-counts \
    --metadata run/cells_metadata.tsv --export --out run/cells_clusters --threads "$threads"

status=0
check() {
    local name=$1
    shift
    echo "-- $name"
    if "$@"; then echo "$name: identical"; else echo "$name: DIFFERS" >&2; status=1; fi
}
check saved "$bin" validate emptydrops --candidate "$tmp/inprocess/run" --saved "$saved_mtx" --json "$tmp/checks/saved.json"
# two/run has cells_metadata.tsv only as the second command's input; its manifest is scrust emptydrops' own
check a_files $py "$root/validation/python/compare_runs.py" "$tmp/two/run" "$tmp/inprocess/run" --ignore summary.json:run \
    --ignore summary.json:files --ignore summary.json:result.cluster --json "$tmp/checks/a_files.json"
check b_saved $py "$root/validation/python/compare_saved_clustering.py" "$tmp/inprocess/run/cells_clusters" "$saved" \
    --panel "$root/validation/clustering_panel.tsv" --object "filtered_seurat_emptydrops_$obj" --json "$tmp/checks/b_saved.json"
check b_object $py "$root/validation/python/compare_saved_object.py" "$tmp/inprocess/run/cells_clusters" "$saved" \
    --json "$tmp/checks/b_object.json"
manifests() { "$bin" validate manifest --dir "$tmp/inprocess/run" && "$bin" validate manifest --dir "$tmp/two/run/cells_clusters"; }
check manifests manifests

mv "$tmp" "$out"
echo "status: $obj $([ $status -eq 0 ] && echo PASS || echo FAIL)"
exit $status
