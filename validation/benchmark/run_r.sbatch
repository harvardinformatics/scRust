#!/bin/bash
# Benchmark (scRust data/benchmarks): one run of a preprocessing-workflow R script, as the
# workflow's job runs it, with phase markers (scripts/workflow/scripts/, made by
# make_workflow_copies.py: the workflow's scripts plus marker lines, nothing else changed).
# Tool cluster_regress (milestone M15b) runs the clustering scripts as they were before the
# workflow's commit 8d34de1, with SCTransform(vars.to.regress = "percent.mt")
# (validation/benchmark/workflow_regress/), and checks the clusters against M15b's R reference run
# of the same chain (validation/slurm/m15b_references.sbatch, case pm).
# Tool scdblfinder (milestone M26) runs scdblfinder.R as the workflow's rerun after its fix ran it
# (validation/benchmark/workflow_scdblfinder/, the pipeline at eafeafe), and checks scDblFinder's
# messages against the rerun's job log (M18's export, log.json) and the clusters against the numbers
# that job logged (validation/scdblfinder_recluster_panel.tsv).
# Tool emptydrops (milestone M32) runs emptydrops.R as the workflow's rerun of 2026-12-03 ran it
# (validation/benchmark/workflow_emptydrops/, the pipeline at eafeafe), and checks the clusters against the
# numbers that job logged (validation/clustering_panel.tsv) and the called cells' matrix directory against the
# rerun's saved <sample>_emptydrops_filtered_matrix/ (decompressed, file by file).
# Tool decontx (milestone M39) runs decontx.R as the workflow's rerun of 2026-12-03 ran it
# (validation/benchmark/workflow_decontx/, the pipeline at eafeafe; DECONTX_THREADS=1, as the rule's threads), and
# checks the clusters against the numbers that job logged (validation/clustering_panel.tsv) and the cells dropped
# after rounding against M33's record of the rerun (validation/decontx_panel.tsv).
# Tool soupx (milestone M46) runs soupx.R as the workflow's rerun of 2026-12-03 ran it
# (validation/benchmark/workflow_soupx/, the pipeline at eafeafe), and checks the clusters against the numbers that
# job logged (validation/clustering_panel.tsv) and SoupX's messages (the markers, the estimates, rho, the fallback,
# the expansion) against that job's log (validation/soupx_panel.tsv's log), in order.
#
#   sbatch --mem=<mem> --time=<time> --job-name=bench-r-<tool> run_r.sbatch <tool> <object> <rep>
#   (submit_r.sh takes <mem> and <time> from r_runs.tsv)
#
# As the workflow's job (profiles/slurm: cpus_per_task 1; Snakemake's shell() sets the six
# *_NUM_THREADS variables to the rule's threads, 1; OPENBLAS_CORETYPE unset; the production R
# env d3ca7f730a70e6f748bb65a12a5ed3f9_; SCRNASEQ_PREPROCESS_SEED=12345; cwd holding
# workflow/scripts/): R is pinned to one CPU. The job has a second CPU for the sampler
# (procmon.py: /proc of the R process every 50 ms), so sampling takes nothing from R's CPU.
# The inputs are evicted from this node's page cache first, so R reads them from Lustre, as a
# workflow job on a fresh node does.
#
# Output: runs/r/<tool>/<object>/rep<rep>/ (a .partial.<jobid> directory until it finishes):
#   markers.tsv          the R process's phase marks (bench_markers.R)
#   procmon.*            the sampler's record (samples gzipped)
#   env.txt, outputs.tsv node, CPU, OpenBLAS kernel; the outputs' sizes (the large ones are then
#                        deleted: only the small files are kept)
#   check.txt            nclusters / cluster ids against the workflow's saved run (panel log)
#   stderr.txt           R's messages (the workflow's log)
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a[32608,24102,24105-24112,24201-24212,26105-26112,26201-26212]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=data/benchmarks/logs/%x-%j.log

set -uo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

# The partition mixes Xeon Platinum 8480+ (holy8a24xxx, 26xxx: excluded above) and 8480CL nodes
# (holy8a28xxx, 30xxx, 32xxx, where the workflow's jobs ran); every run of this benchmark is on
# an 8480CL, so R and Rust share the CPU model
model=$(lscpu | sed -n 's/^Model name: *//p')
case $model in *8480CL*) ;; *) echo "$(hostname -s): CPU model '$model', not an 8480CL; not run" >&2; exit 3 ;; esac

[ $# -eq 3 ] || { echo "usage: run_r.sbatch <tool> <object> <rep>" >&2; exit 2; }
tool=$1 obj=$2 rep=$3
S=$(realpath "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}")  # the repository (submit from its top directory)
B=$S/data/benchmarks
REnv=/n/holylfs05/LABS/informatics/Users/afreedman/smk-conda-envs/d3ca7f730a70e6f748bb65a12a5ed3f9_
SCRUST=$B/bin/scrust-b6f6e4e
PY="env PYTHONNOUSERSITE=1 /usr/bin/python3 -I"

line=$(awk -F'\t' -v t="$tool" -v o="$obj" '$1 == t && $2 == o' "$S/validation/benchmark/r_runs.tsv")
[ -n "$line" ] || { echo "no run $tool $obj in r_runs.tsv" >&2; exit 2; }
IFS=$'\t' read -r _t _o rule script mem tlimit inputs args <<< "$line"

final=$B/runs/r/$tool/$obj/rep$rep
[ -e "$final" ] && { echo "$final exists" >&2; exit 0; }
run=$final.partial.${SLURM_JOB_ID:-local}
rm -rf "$run"
mkdir -p "$run/out" "$run/work"
wf=workflow
[ "$tool" = cluster_regress ] && wf=workflow_regress
[ "$tool" = scdblfinder ] && wf=workflow_scdblfinder
[ "$tool" = emptydrops ] && wf=workflow_emptydrops
[ "$tool" = decontx ] && wf=workflow_decontx
[ "$tool" = soupx ] && wf=workflow_soupx
ln -s "$S/validation/benchmark/$wf" "$run/work/workflow"
args=${args//\{out\}/$run/out}

# the OpenBLAS kernel these nodes give the workflow's libopenblas with OPENBLAS_CORETYPE unset
# (scRust's rust-dev env has the build-identical OpenBLAS 0.3.34; `scrust fingerprint` reports it)
unset OPENBLAS_CORETYPE
core=$(env -u OPENBLAS_CORETYPE OPENBLAS_NUM_THREADS=1 "$SCRUST" fingerprint 2>/dev/null | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
{
    echo "job=${SLURM_JOB_ID:-local} host=$(hostname -s) cpu=$(lscpu | sed -n 's/^Model name: *//p' | tr ' ' '_')"
    echo "kernel=$(uname -r) cpus=$(taskset -cp $$ | sed 's/.*: //') mem_request=${SLURM_MEM_PER_NODE:-?}M openblas_core=$core"
    echo "tool=$tool object=$obj rule=$rule script=$script rep=$rep"
    echo "R=$REnv/bin/Rscript $("$REnv/bin/R" --version | head -n 1)"
    echo "copies: $(sed -n 1p "$S/validation/benchmark/$wf/SOURCES.tsv")"
    echo "start=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$run/env.txt"
cat "$run/env.txt"
[ "$core" = SapphireRapids ] || echo "WARNING: OpenBLAS core '$core', not SapphireRapids" | tee -a "$run/env.txt"

watch=()
evict=()
IFS=';' read -r -a ins <<< "$inputs"
for p in "${ins[@]}"; do watch+=(--watch "$p"); evict+=(--evict "$p"); done

cd "$run/work"
# shellcheck disable=SC2086
$PY "$S/validation/benchmark/procmon.py" --out "$run/procmon" --interval 0.05 --child-ncpus 1 \
    "${watch[@]}" --watch "$run/out" --watch "$run/work" "${evict[@]}" -- \
    env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS -u PERL5LIB -u OPENBLAS_CORETYPE \
        PYTHONNOUSERSITE=1 PATH="$REnv/bin:$PATH" \
        OMP_NUM_THREADS=1 GOTO_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
        SCRNASEQ_PREPROCESS_SEED=12345 DECONTX_THREADS=1 BENCH_MARKERS="$run/markers.tsv" \
        "$REnv/bin/Rscript" "workflow/scripts/$script" $args \
    > "$run/stderr.txt" 2>&1
status=$?
cd "$run"
echo "end=$(date -u +%Y-%m-%dT%H:%M:%SZ) exit=$status" >> "$run/env.txt"
tail -n 5 "$run/stderr.txt"
echo "exit=$status"

# the outputs: sizes (and Rplots.pdf, which SoupX's autoEstCont draws into the cwd)
find "$run/out" "$run/work" -type f -printf '%s\t%P\t%p\n' | sort -k3 > "$run/outputs.tsv"
cat "$run/outputs.tsv"

# check: the number of clusters and their ids against the workflow's run (clustering_panel.tsv
# log_final_clusters for the clustering rules; the saved DoubletFinder log for doubletfinder)
{
    ncl=$(cat "$run"/out/*_nclusters.txt 2>/dev/null)
    echo "nclusters=$ncl ids=$(paste -sd, "$run"/out/*_cluster_ids.txt 2>/dev/null)"
    if [ "$tool" = cluster ] || [ "$tool" = emptydrops ] || [ "$tool" = decontx ] || [ "$tool" = soupx ]; then
        want=$(awk -F'\t' -v o="$obj" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $1 == o {print $c["log_final_clusters"]}' \
            $S/validation/clustering_panel.tsv)
        echo "workflow's final clusters (clustering_panel.tsv): $want"
        [ "$ncl" = "$want" ] && echo "nclusters: same" || echo "nclusters: DIFFERENT"
    fi
    if [ "$tool" = cluster_regress ]; then
        refrun=$(ls -d "$S"/data/clustering/m15b/runs/"$obj"/pm/direct-production-* 2>/dev/null | grep -v partial | head -n 1)
        want=$(cat "$refrun/nclusters.txt" 2>/dev/null)
        echo "M15b's R reference run's final clusters ($refrun): $want"
        [ "$ncl" = "$want" ] && cmp -s <(paste -sd, "$run"/out/*_cluster_ids.txt) <(paste -sd, "$refrun/cluster_ids.txt") \
            && echo "nclusters: same" || echo "nclusters: DIFFERENT"
    fi
    if [ "$tool" = scdblfinder ]; then
        want=$(awk -F'\t' -v o="scdblfinder_rerun_$obj" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $1 == o {print $c["log_final_clusters"]}' \
            $S/validation/scdblfinder_recluster_panel.tsv)
        echo "the rerun's final clusters (scdblfinder_recluster_panel.tsv): $want"
        [ "$ncl" = "$want" ] && echo "nclusters: same" || echo "nclusters: DIFFERENT"
        # scDblFinder's messages, in order, as the rerun's job logged them (so the doublets called)
        $PY -c 'import json, sys
want = json.load(open(sys.argv[1]))["messages"]
got = [l.rstrip("\n") for l in open(sys.argv[2])]
i = 0
for l in got:
    if i < len(want) and l == want[i]:
        i += 1
print("scdblfinder messages: same" if i == len(want) else "scdblfinder messages: DIFFERENT (%d of %d found in order)" % (i, len(want)))' \
            "$S/data/scdblfinder/$obj/export/rerun/saved/log.json" "$run/stderr.txt"
    fi
    if [ "$tool" = emptydrops ]; then
        # the called cells' 10x directory, as the rerun saved it (gzip's header aside)
        sample=${obj#filtered_seurat_emptydrops_}
        saved=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/results/emptydrops/${sample}_emptydrops_filtered_matrix
        ok=1
        for f in matrix.mtx.gz barcodes.tsv.gz features.tsv.gz; do
            cmp -s <(zcat "$run/out/${sample}_emptydrops_filtered_matrix/$f") <(zcat "$saved/$f") || { ok=0; echo "$f: DIFFERENT"; }
        done
        [ $ok = 1 ] && echo "emptydrops matrix: same" || echo "emptydrops matrix: DIFFERENT"
    fi
    if [ "$tool" = decontx ]; then
        # the cells decontx.R drops after rounding, against the number M33 recorded for the rerun's run
        # (validation/decontx_panel.tsv's dropped; the message is printed only when it is not 0)
        got=$(sed -n 's/^decontx: dropping \([0-9]*\) cell(s).*/\1/p' "$run/stderr.txt")
        want=$(awk -F'\t' -v r="${obj#decontx_raw_}" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $1 == r {print $c["dropped"]}' \
            $S/validation/decontx_panel.tsv)
        echo "dropped cells: ${got:-0}; the rerun's (decontx_panel.tsv): $want"
        [ "${got:-0}" = "$want" ] && echo "dropped: same" || echo "dropped: DIFFERENT"
    fi
    if [ "$tool" = soupx ]; then
        # SoupX's own messages, in order, against the rerun's job log (the markers, the estimates, rho, the fallback
        # to forceAccept, the expansion to cells)
        log=$(awk -F'\t' -v r="${obj#soupx_}" 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next} $1 == r {print $c["log"]}' \
            $S/validation/soupx_panel.tsv)
        pat='genes passed tf-idf cut-off|independent estimates of rho|^Estimated global rho|^autoEstCont failed|^Expanding counts from'
        want=$(grep -E "$pat" "/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/$log")
        got=$(grep -E "$pat" "$run/stderr.txt")
        echo "soupx messages ($(printf '%s\n' "$want" | grep -c .) in the rerun's log $log):"
        printf '%s\n' "$got"
        [ -n "$want" ] && [ "$got" = "$want" ] && echo "soupx messages: same" || echo "soupx messages: DIFFERENT"
    fi
} > "$run/check.txt" 2>&1
cat "$run/check.txt"

# keep the small files; delete the large outputs (.rds, the emptyDrops matrix) after recording sizes
find "$run/out" -type f -size +1M -delete
find "$run/out" -depth -type d -empty -delete 2>/dev/null
gzip -f "$run/procmon.samples.tsv"
rm -f "$run/work/workflow"
cd "$B"
if [ "$status" = 0 ]; then
    mv "$run" "$final"
else
    echo "FAILED: kept in $run" >&2
fi
exit $status
