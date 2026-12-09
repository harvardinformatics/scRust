#!/bin/bash
# Milestone M24 (docs/PLAN.md D3, D5 "Re-clustering" and "In memory"): the singlets' re-clustering in
# process (scrust scdblfinder --recluster) on the five tier-T objects (both routes) and the five tier-P
# objects (RNA route), in one profile (portable: OPENBLAS_CORETYPE=Haswell, any node; production:
# OpenBLAS's own kernel on Sapphire Rapids, as the saved objects were made). The checks, as K12's
# (M15) for scrust doubletfinder:
#  (a) the in-process route's files equal the two-command route's (scrust scdblfinder, then scrust
#      cluster --counts <out>/singlets --preset workflow [--export]), byte for byte, apart from the
#      timings and the command line in summary.json; each route runs in a working directory of its own
#      with the same relative paths, so the paths they record are the same; and every manifest checks;
#  (b) against the saved scDblFinder object's re-clustering (validation/slurm/m24_export.sbatch's
#      exports; for the SCT route, M8's exports of the test references saved before the fix): the
#      labels and levels, silhouette widths, purities, the RNA columns and, with the export,
#      nCount_SCT and nFeature_SCT; on P also the numbers the rerun's job logged
#      (validation/scdblfinder_recluster_panel.tsv);
#  (c) without --recluster, scrust scdblfinder's files against M23's run of the same object, route
#      and profile (data/scdblfinder/m23/<profile>/), byte for byte, and its summary's result;
#  memory: the in-process run's peak RSS against the two commands' and M23's run's (checks/memory.tsv).
# In the portable profile, (b) is reported, its differences graded by the floor elsewhere (M11, M12).
#
#   SCRUST_BIN=<copy> sbatch --array=1-15 validation/slurm/m24_recluster.sbatch portable|production
#
# Tasks 1-5: tier T, RNA route; 6-10: tier P, RNA route; 11-15: tier T, SCT route. Output, never
# overwritten: data/scdblfinder/m24/<profile>/<object>_<route>/: the routes' directories (inprocess/,
# inprocess_export/, two/, two_export/), checks/*.json, checks/memory.tsv, time_*.txt, stderr_*.txt,
# fingerprint.json. Exit status 1 unless (a) and (c) hold, and in the production profile (b) too.
#
#SBATCH --job-name=scrust-m24-rc
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=0-03:00:00
#SBATCH --output=%x-%A_%a.sbatch.log

set -euo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
root=$PWD
[ $# -eq 1 ] || { echo "usage: m24_recluster.sbatch portable|production" >&2; exit 2; }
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
     "$(rustc --version) commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
bin=$(realpath "${SCRUST_BIN:-target/release/scrust}")
[ -x "$bin" ] || { echo "no $bin" >&2; exit 1; }
echo "binary=$bin sha256=$(sha256sum "$bin" | cut -c1-16) $("$bin" --version)"
threads=${SLURM_CPUS_PER_TASK:-1}

TIER_T=(soupx_tenx_test soupx_emptydrops_test decontx_raw_tenx_test decontx_raw_emptydrops_test cellbender_fromraw_test)
TIER_P=(soupx_tenx_SRR18256555 soupx_tenx_10xmousebrain soupx_emptydrops_4500871lane soupx_emptydrops_sscovelli cellbender_fromraw_ghirsutum2)
i=${SLURM_ARRAY_TASK_ID:?submit as an array job: --array=1-15}
if [ "$i" -le 5 ]; then
    obj=${TIER_T[$((i - 1))]} tier=T route=rna
    saved=$root/data/clustering/scdblfinder_testref_$obj/saved
elif [ "$i" -le 10 ]; then
    obj=${TIER_P[$((i - 6))]} tier=P route=rna
    saved=$root/data/clustering/scdblfinder_rerun_$obj/saved
elif [ "$i" -le 15 ]; then
    obj=${TIER_T[$((i - 11))]} tier=T route=sct
    saved=$root/data/clustering/scdblfinder_$obj/saved
else
    echo "no task $i" >&2; exit 2
fi

core=$("$bin" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
if [ "$profile" = production ] && [ "$core" != SapphireRapids ]; then
    echo "$obj: the production profile needs the SapphireRapids kernel; this node gives '$core'" >&2
    exit 1
fi
inp=$root/data/doubletfinder/$obj/input
m23=$root/data/scdblfinder/m23/$profile/$obj/$route
for f in "$inp/matrix.mtx.gz" "$saved/metadata.tsv" "$m23/summary.json"; do
    [ -f "$f" ] || { echo "$obj: no $f" >&2; exit 1; }
done
out=$root/data/scdblfinder/m24/$profile/${obj}_$route
[ -e "$out" ] && { echo "skip $out: exists"; exit 0; }
tmp=$out.partial.${SLURM_JOB_ID:-local}
rm -rf "$tmp"
mkdir -p "$tmp"/{inprocess,inprocess_export,two,two_export/run,checks}
"$bin" fingerprint > "$tmp/fingerprint.json"
echo "== task $i: $obj (tier $tier, $route route) on $(hostname -s), $profile profile (OpenBLAS $core), $threads threads"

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
given=(--counts "$inp" --input-assay "$route" --out run --threads "$threads")
run inprocess "$tmp/inprocess" scdblfinder "${given[@]}" --recluster
run inprocess_export "$tmp/inprocess_export" scdblfinder "${given[@]}" --recluster --recluster-export
run two_sdf "$tmp/two" scdblfinder "${given[@]}"
run two_cluster "$tmp/two" cluster --counts run/singlets --preset workflow --out run/singlets_clusters --threads "$threads"
# the export's second command reads the same singlets/ (a link), at the same relative path
ln -s ../../two/run/singlets "$tmp/two_export/run/singlets"
run two_cluster_export "$tmp/two_export" cluster --counts run/singlets --preset workflow --export --out run/singlets_clusters --threads "$threads"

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
    --ignore summary.json:result.recluster --json "$tmp/checks/a_files.json"
check a_export a cmp_runs "$tmp/two_export/run/singlets_clusters" "$tmp/inprocess_export/run/singlets_clusters" --json "$tmp/checks/a_export.json"
manifests() { "$bin" validate manifest --dir "$tmp/inprocess/run" && "$bin" validate manifest --dir "$tmp/inprocess_export/run"; }
check manifests a manifests
# (c): the first command of the two-command route is scrust scdblfinder without the new options
check c_m23 c cmp_runs "$m23" "$tmp/two/run" --result-only --only-right singlets_clusters --json "$tmp/checks/c_m23.json"
logged=()
[ "$tier" = P ] && logged=(--panel "$root/validation/scdblfinder_recluster_panel.tsv" --object "scdblfinder_rerun_$obj")
check b_saved b saved_cmp "$tmp/inprocess_export/run/singlets_clusters" "$saved" "${logged[@]}" --json "$tmp/checks/b_saved.json"

# memory: peak RSS (KiB) of the in-process run, of each command of the two-command route, and M23's run
rss() { sed -n 's/^\s*Maximum resident set size (kbytes): //p' "$1"; }
m23_rss=$($py -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"]["peak_rss_kib"])' "$m23/summary.json")
{
    printf 'object\troute\tprofile\tinprocess_kib\ttwo_scdblfinder_kib\ttwo_cluster_kib\tm23_kib\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$obj" "$route" "$profile" "$(rss "$tmp/time_inprocess.txt")" \
        "$(rss "$tmp/time_two_sdf.txt")" "$(rss "$tmp/time_two_cluster.txt")" "$m23_rss"
} > "$tmp/checks/memory.tsv"
cat "$tmp/checks/memory.tsv"

mv "$tmp" "$out"
echo "status: (a), (c) $([ $status -eq 0 ] && echo identical || echo DIFFER); against the saved objects $([ $bstatus -eq 0 ] && echo identical || echo "differs ($profile profile)")"
[ "$profile" = production ] && [ $bstatus -ne 0 ] && status=1
exit $status
