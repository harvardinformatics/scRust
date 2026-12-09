#!/bin/bash
# Milestone M25 (docs/PLAN.md D4 "Full panel", D5, D6): `scrust scdblfinder --recluster` on each of the 150
# outputs of the workflow's rerun after its fix (validation/scdblfinder_panel.tsv; RNA route), from M2's
# and M7's export of its input, in the production profile on the CPU type every rerun job ran on (Sapphire
# Rapids, OpenBLAS's own kernel). Two routes, each in a working directory of its own with the same
# relative paths, so the paths the runs record are the same:
#   inprocess/   scrust scdblfinder --counts <input> --out run --recluster: the whole rule in one process
#   two/         scrust scdblfinder --counts <input> --out run, then scrust cluster --counts run/singlets
#                --preset workflow --out run/singlets_clusters
# The checks, each into checks/<name>.json (and printed):
#   saved      inprocess/run against the saved output (scrust validate scdblfinder --saved, M18's export):
#              the doublet set, the singlets in order, singlets/ against the saved object's RNA counts,
#              and scDblFinder's messages in the job's log, line for line
#   a_files    inprocess/run against two/run: scDblFinder's files, and singlets_clusters/ against the
#              second command's output, byte for byte, the summaries' timings and command line aside
#              (with the export too on T and P: m24_recluster.sbatch)
#   b_saved    inprocess/run/singlets_clusters against the saved object's re-clustering (the export of
#              m24_export.sbatch): labels, levels, silhouette widths, purities, the RNA columns, and the
#              numbers FindClusters logged in the job (validation/scdblfinder_recluster_panel.tsv)
#   manifests  scrust validate manifest on inprocess/run (with its nested output) and on the second command's
#              output, two/run/singlets_clusters
# Memory and time: /usr/bin/time -v of every run (time_*.txt), for the summary against the workflow job.
#
# One array task per object (task i: the table's data row i). From the repository's top directory, with a
# pinned copy of the binary and m24_export.sbatch's 150 exports done:
#   SCRUST_BIN=<copy> sbatch --array=1-150%50 [--output=<dir>/%x-%A_%a.log] validation/slurm/m25_panel.sbatch
# Output, never overwritten: data/scdblfinder/m25/<object>/ (written as <object>.partial.<job> first).
# Exit status 1 unless every check holds.
#
#SBATCH --job-name=scrust-m25-panel
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-04:00:00
#SBATCH --output=%x-%A_%a.sbatch.log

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

panel=validation/scdblfinder_panel.tsv
i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-150%50}
obj=$(awk -F'\t' -v i="$i" 'NR == i + 1 { print $1 }' "$panel")
[ -n "$obj" ] || { echo "$panel has no data row $i" >&2; exit 2; }
core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
[ "$core" = SapphireRapids ] || { echo "$obj: the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2; exit 1; }
inp=$root/data/doubletfinder/$obj/input
saved_out=$root/data/scdblfinder/$obj/export/rerun/saved
saved_rc=$root/data/clustering/scdblfinder_rerun_$obj/saved
for f in "$inp/matrix.mtx.gz" "$saved_out/log.json" "$saved_rc/metadata.tsv"; do
    [ -f "$f" ] || { echo "$obj: no $f" >&2; exit 1; }
done
out=$root/data/scdblfinder/m25/$obj
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{inprocess,two,checks}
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
run inprocess "$tmp/inprocess" scdblfinder --counts "$inp" --out run --threads "$threads" --recluster
run two_sdf "$tmp/two" scdblfinder --counts "$inp" --out run --threads "$threads"
run two_cluster "$tmp/two" cluster --counts run/singlets --preset workflow --out run/singlets_clusters --threads "$threads"

status=0
check() {
    local name=$1
    shift
    echo "-- $name"
    if "$@"; then echo "$name: identical"; else echo "$name: DIFFERS" >&2; status=1; fi
}
check saved "$bin" validate scdblfinder --candidate "$tmp/inprocess/run" --saved "$saved_out" --json "$tmp/checks/saved.json"
check a_files $py "$root/validation/python/compare_runs.py" "$tmp/two/run" "$tmp/inprocess/run" --ignore summary.json:run \
    --ignore summary.json:files --ignore summary.json:result.recluster --json "$tmp/checks/a_files.json"
check b_saved $py "$root/validation/python/compare_saved_clustering.py" "$tmp/inprocess/run/singlets_clusters" "$saved_rc" \
    --panel "$root/validation/scdblfinder_recluster_panel.tsv" --object "scdblfinder_rerun_$obj" --json "$tmp/checks/b_saved.json"
# two/run's own manifest is scrust scdblfinder's, made before the second command wrote singlets_clusters/ there:
# that directory is checked as the output it is
manifests() { "$bin" validate manifest --dir "$tmp/inprocess/run" && "$bin" validate manifest --dir "$tmp/two/run/singlets_clusters"; }
check manifests manifests

mv "$tmp" "$out"
echo "status: $obj $([ $status -eq 0 ] && echo PASS || echo FAIL)"
exit $status
