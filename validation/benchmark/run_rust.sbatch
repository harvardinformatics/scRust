#!/bin/bash
# Benchmark (scRust data/benchmarks): the Rust ports' runs for one object, one repeat.
#
#   sbatch --job-name=bench-rust-<tool> run_rust.sbatch cluster <object> <rep>
#     scrust cluster --counts data/clustering/<object>/input --preset workflow [--export],
#     at 1 and 32 threads: variants n1, x1, n32, x32 (n: without --export, x: with it), in
#     that order
#   SCRUST_BIN=<binary> sbatch --job-name=bench-rust-<tool> run_rust.sbatch cluster_regress <object> <rep>
#     milestone M15b: as cluster, with SCTransform's vars.to.regress = "percent.mt" (--vars-to-regress
#     percent.mt; where the workflow's pattern finds no feature, which scrust refuses, the same
#     all-zero covariate through --mt-genes data/clustering/m15b/inputs/<object>/zero_genes.txt, as
#     M15b's validation runs); variants n1, x1, n32, x32; checked against M15b's validation run.
#     VARIANTS="b1 b32" adds to a repeat the same binary's chain without the regression (b: as n,
#     checked against the cluster tool's reference), the like for like for what the regression costs
#   sbatch --job-name=bench-rust-<tool> run_rust.sbatch doubletfinder <object> <rep>
#     scrust doubletfinder --counts data/doubletfinder/<object>/input --clusters .../seurat_clusters.tsv,
#     then scrust cluster --counts <its singlets/> --preset workflow --export (the clustering of
#     the singlets that the workflow's doubletfinder.R runs after DoubletFinder), at 1 and 32
#     threads: variants d1 + r1, d32 + r32
#   SCRUST_BIN=<binary> sbatch --job-name=bench-rust-<tool> run_rust.sbatch doubletfinder_m15 <object> <rep>
#     milestone M15, with one binary: d and r as above; h: scrust doubletfinder without --clusters
#     (clustering on the fly); p: the whole rule in one process, scrust doubletfinder --clusters ...
#     --recluster --recluster-export (the singlets re-clustered from memory, with the export as r
#     has it), at 1 and 32 threads: variants d1, r1, h1, p1, d32, r32, h32, p32, in that order.
#     VARIANTS="<some of d r h p>" runs only those, into the repeat's existing directory, replacing
#     them there (a later binary measured for the variants whose code it changes)
#   SCRUST_BIN=<binary> sbatch --job-name=bench-rust-<tool> run_rust.sbatch scdblfinder <object> <rep>
#     milestone M26, with one binary: s: scrust scdblfinder --counts data/doubletfinder/<object>/input
#     (scDblFinder alone; its files against R's direct run in the production profile, M18); r: scrust
#     cluster --counts <its singlets/> --preset workflow --export (the re-clustering of the singlets
#     that scdblfinder.R runs after scDblFinder); p: the whole rule in one process, scrust scdblfinder
#     --recluster --recluster-export (its singlets_clusters/ against r's files), at 1 and 32 threads:
#     variants s1, r1, p1, s32, r32, p32, in that order (VARIANTS as for doubletfinder_m15)
#   SCRUST_BIN=<binary> sbatch --job-name=bench-rust-<tool> run_rust.sbatch scdblfinder_xgb <object> <rep>
#     xgboost's training on --threads (branch xgb_parallel_dev): scrust scdblfinder (scDblFinder alone,
#     as M26's s) with M26's binary ($SCRUST_BIN_BASE, default bin/scrust-a92100a; variants a1, a32)
#     and with $SCRUST_BIN (s1, s32), on the same node, in the order a1 s1 a32 s32; every run's files
#     against R's direct run (M18) and s's against a's of the same thread count, byte for byte
#   SCRUST_BIN=<binary> sbatch --job-name=bench-rust-<tool> run_rust.sbatch emptydrops filtered_seurat_emptydrops_<sample> <rep>
#     milestone M32, with one binary: e: scrust emptydrops --raw <the raw matrix> (emptyDrops alone; its files
#     against R's direct run in the production profile, M27, through scrust validate emptydrops); c: scrust cluster
#     --counts <its cells/> --preset workflow --percent-mt --log-norm-counts --metadata <cells_metadata.tsv> --export
#     (the clustering emptydrops.R runs after the call, with the saved object's own parts; the metadata file is
#     M32's panel run's, data/emptydrops/m32/panel/<sample>/); p: the whole rule in one process, scrust emptydrops
#     --cluster --cluster-export --sample <sample> (its cells/ against e's, its cells_clusters/ against c's), at 1
#     and 32 threads: variants e1, c1, p1, e32, c32, p32, in that order (VARIANTS as for doubletfinder_m15)
#   SCRUST_BIN=<binary> sbatch --job-name=bench-rust-<tool> run_rust.sbatch decontx decontx_raw_<run> <rep>
#     milestone M39, with one binary, the filtered and raw matrices read in place with the base object's labels
#     (M33's export/base/labels.tsv): d: scrust decontx --counts <filtered> --clusters <labels> --raw <raw> (decontX
#     alone, as the workflow needs it); u: the same with --umap (decontX's UMAP too, which R's decontX always
#     computes: the like for like for R's call); c: scrust cluster --counts <d's decontaminated/> --preset workflow
#     --percent-mt --export (the clustering decontx.R runs after the call); p: the whole rule in one process, scrust
#     decontx ... --cluster --cluster-export. d's, u's and p's files against R's direct run in the production
#     profile (M33's direct-production-c1, through scrust validate decontx); p's decontX files against d's, its
#     decontaminated_clusters/ against c's. At 1 and 32 threads: variants d1, u1, c1, p1, d32, u32, c32, p32, in
#     that order (VARIANTS as for doubletfinder_m15)
#   SCRUST_SOUPX_BIN=<binary> SCRUST_BIN=<binary> sbatch --job-name=bench-rust-<tool> run_rust.sbatch soupx soupx_<run> <rep>
#     milestone M46, with one pair of binaries (scrust-soupx runs scrust cluster as a separate program, found by
#     --scrust), the filtered and raw matrices read in place with the base object's labels (M33's
#     export/base/labels.tsv): s: scrust-soupx --counts <filtered> --clusters <labels> --raw <raw> (SoupX alone);
#     c: scrust cluster --counts <s's corrected/> --preset workflow --percent-mt --export (the clustering soupx.R
#     runs after SoupX); p: the whole rule in one command, scrust-soupx ... --cluster --cluster-export (its CPU time
#     and peak include its scrust cluster child's: wait4's rusage). s's and p's files against R's direct run in the
#     production profile (M41's direct-production-c1, through scrust-soupx validate --reference); p's SoupX files
#     against s's, its corrected_clusters/ against c's. At 1 and 32 threads: variants s1, c1, p1, s32, c32, p32, in
#     that order (VARIANTS as for doubletfinder_m15)
#
# Submit from the repository's top directory (the paths below are the repository's). The binary is
# $SCRUST_BIN, by default main's code as verified for M13 (data/benchmarks/bin/scrust-b6f6e4e,
# sha256 6b373bdc...), which made the first tables; in the production profile (OPENBLAS_CORETYPE
# unset: env.sh with OPENBLAS_CORETYPE=auto; the OpenBLAS kernel must be SapphireRapids;
# OPENBLAS_NUM_THREADS=1, scrust splits its own work).
# The job has 33 CPUs: each run gets 32 (as M13's benchmark: --threads 1 or 32 on 32 CPUs) and
# the sampler (procmon.py, /proc every 10 ms) the 33rd. Before each run, its inputs are evicted
# from this node's page cache (procmon --evict), so every run reads them from Lustre.
#
# Output: runs/rust/<tool>/<object>/rep<rep>/<variant>/ (.partial.<jobid> until the job ends):
#   procmon.*, stderr.txt, summary.json (the run's own record: run.phases), outputs.tsv (every
#   output file's size; the large ones are then deleted), same.txt (outputs against the
#   reference runs, byte for byte), env.txt (node, CPU, kernel, binary, OpenBLAS kernel)
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a[32608,24102,24105-24112,24201-24212,26105-26112,26201-26212]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=33
#SBATCH --mem=48G
#SBATCH --time=0-01:30:00
#SBATCH --output=data/benchmarks/logs/%x-%j.log

set -uo pipefail
source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

# The partition mixes Xeon Platinum 8480+ (holy8a24xxx, 26xxx: excluded above) and 8480CL nodes
# (holy8a28xxx, 30xxx, 32xxx, where the workflow's jobs ran); every run of this benchmark is on
# an 8480CL, so R and Rust share the CPU model
model=$(lscpu | sed -n 's/^Model name: *//p')
case $model in *8480CL*) ;; *) echo "$(hostname -s): CPU model '$model', not an 8480CL; not run" >&2; exit 3 ;; esac

[ $# -eq 3 ] || { echo "usage: run_rust.sbatch cluster|cluster_regress|doubletfinder|doubletfinder_m15|scdblfinder|scdblfinder_xgb|emptydrops|decontx|soupx <object> <rep>" >&2; exit 2; }
tool=$1 obj=$2 rep=$3
S=$(realpath "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}")  # the repository (submit from its top directory)
B=$S/data/benchmarks
BIN=${SCRUST_BIN:-$B/bin/scrust-b6f6e4e}
PY="env PYTHONNOUSERSITE=1 /usr/bin/python3 -I"

final=$B/runs/rust/$tool/$obj/rep$rep
if [ -e "$final" ] && [ -z "${VARIANTS:-}" ]; then
    echo "$final exists" >&2
    exit 0
fi
want() { [[ " ${VARIANTS:-d r h p s} " == *" $1 "* ]]; }
run=$final.partial.${SLURM_JOB_ID:-local}
rm -rf "$run"
mkdir -p "$run"

# production profile (env.sh: OPENBLAS_CORETYPE=auto -> unset; OPENBLAS_NUM_THREADS=1)
export OPENBLAS_CORETYPE=auto
source "$S/env.sh" || { echo "env.sh failed" >&2; exit 1; }
core=$("$BIN" fingerprint | sed -n 's/.*"openblas_corename": *"\([^"]*\)".*/\1/p' | head -n 1)
{
    echo "job=${SLURM_JOB_ID:-local} host=$(hostname -s) cpu=$(lscpu | sed -n 's/^Model name: *//p' | tr ' ' '_')"
    echo "kernel=$(uname -r) cpus=$(taskset -cp $$ | sed 's/.*: //') openblas_core=$core OPENBLAS_CORETYPE=${OPENBLAS_CORETYPE:-unset} OPENBLAS_NUM_THREADS=$OPENBLAS_NUM_THREADS"
    echo "binary=$BIN sha256=$(sha256sum "$BIN" | cut -c1-16) $("$BIN" --version) libopenblas=$(ldd "$BIN" | awk '/libopenblas/ {print $3}')"
    echo "tool=$tool object=$obj rep=$rep start=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$run/env.txt"
cat "$run/env.txt"
[ "$core" = SapphireRapids ] || { echo "the production profile needs SapphireRapids, this node gives '$core'" >&2; exit 1; }

status=0
# one measured run: <variant> <input dirs to watch and evict, ';'-separated> <out dir> -- <scrust args>
measure() {
    local v=$1 input=$2 out=$3
    shift 4
    local d=$run/$v
    mkdir -p "$d"
    cp "$run/env.txt" "$d/env.txt"
    echo "== $v: scrust $*"
    local ins p io=()
    IFS=';' read -r -a ins <<< "$input"
    for p in "${ins[@]}"; do io+=(--watch "$p" --evict "$p"); done
    $PY "$S/validation/benchmark/procmon.py" --out "$d/procmon" --interval 0.01 --child-ncpus 32 \
        "${io[@]}" --watch "$out" -- "$BIN" "$@" > "$d/stdout.txt" 2> "$d/stderr.txt"
    local st=$?
    echo "exit=$st" >> "$d/env.txt"
    tail -n 2 "$d/stderr.txt"
    [ -f "$out/summary.json" ] && cp "$out/summary.json" "$d/summary.json"
    find "$out" -type f -printf '%s\t%P\n' | sort -k2 > "$d/outputs.tsv"
    gzip -f "$d/procmon.samples.tsv"
    $PY -c 'import json,sys; r=json.load(open(sys.argv[1])); print("  wall %.2f s, cpu %.2f s, maxrss %d KiB, samples %d, sampler cpu %.2f s" % (r["wall_s"], r["rusage"]["cpu_s"], r["rusage"]["maxrss_kib"], r["samples"], r["sampler_cpu_s"]))' "$d/procmon.json"
    [ "$st" = 0 ] || status=1
    return $st
}

# outputs against a reference run's, byte for byte: <variant> <out> <ref dir> <file> ...
same() {
    local v=$1 out=$2 ref=$3
    shift 3
    local f
    for f in "$@"; do
        if [ ! -e "$ref/$f" ]; then
            echo "$f: no reference" >> "$run/$v/same.txt"
        elif cmp -s "$out/$f" "$ref/$f"; then
            echo "$f: identical" >> "$run/$v/same.txt"
        elif [[ $f == sct/*.mtx.gz || $f == rna_logcounts.mtx.gz ]] && cmp -s <(zcat "$out/$f" | grep -v '^%') <(zcat "$ref/$f" | grep -v '^%'); then
            # the export's matrices name the command and the input's path in their comment lines
            echo "$f: identical data lines (comment lines name the command's paths)" >> "$run/$v/same.txt"
        else
            echo "$f: DIFFERENT" >> "$run/$v/same.txt"
            status=1
        fi
    done
    echo "  vs $ref: $(grep -c identical "$run/$v/same.txt") identical, $(grep -c DIFFERENT "$run/$v/same.txt") different"
    return 0
}

# keep summary.json (already copied) and small files; delete the rest of an output dir
prune() { rm -rf "$1"; }

scratch=$run/scratch
mkdir -p "$scratch"
case $tool in
cluster)
    input=$S/data/clustering/$obj/input
    ref=$S/data/clustering/$obj/rust/m13-9ce0adb/bench/t1
    for v in n1 x1 n32 x32; do
        t=${v:1}
        out=$scratch/$v
        extra=()
        [ "${v:0:1}" = x ] && extra=(--export)
        measure "$v" "$input" "$out" -- cluster --counts "$input" --preset workflow "${extra[@]}" --out "$out" --threads "$t"
        files=(seurat_clusters.tsv seurat_clusters_levels.txt clusters.tsv optimizer_ids.tsv nclusters.txt cluster_ids.txt pca/embeddings.tsv neighbors/knn_index.tsv neighbors/snn.mtx.gz)
        [ "${v:0:1}" = x ] && files+=(metadata.tsv sct/corrected_counts.mtx.gz sct/scale_data.npy counts/matrix.mtx.gz)
        same "$v" "$out" "$ref" "${files[@]}"
        prune "$out"
    done
    ;;
cluster_regress)
    input=$S/data/clustering/$obj/input
    ref=$(ls -d "$S"/data/clustering/m15b/rust/*/"$obj"/pm/production/run 2>/dev/null | tail -n 1)
    regress=(--vars-to-regress percent.mt)
    zero=$S/data/clustering/m15b/inputs/$obj/zero_genes.txt
    [ -f "$zero" ] && regress+=(--mt-genes "$zero")
    for v in ${VARIANTS:-n1 x1 n32 x32}; do
        t=${v:1}
        out=$scratch/$v
        extra=("${regress[@]}")
        vref=$ref
        case ${v:0:1} in
            x) extra+=(--export) ;;
            b) extra=() vref=$S/data/clustering/$obj/rust/m13-9ce0adb/bench/t1 ;;  # without the regression
        esac
        measure "$v" "$input" "$out" -- cluster --counts "$input" --preset workflow "${extra[@]}" --out "$out" --threads "$t"
        same "$v" "$out" "$vref" seurat_clusters.tsv seurat_clusters_levels.txt clusters.tsv optimizer_ids.tsv nclusters.txt cluster_ids.txt pca/embeddings.tsv neighbors/knn_index.tsv neighbors/snn.mtx.gz
        prune "$out"
    done
    ;;
doubletfinder)
    input=$S/data/doubletfinder/$obj/input
    ref=$S/data/doubletfinder/$obj/runs/direct-production-sapphirerapids
    for t in 1 32; do
        out=$scratch/d$t
        measure "d$t" "$input" "$out" -- doubletfinder --counts "$input" --clusters "$input/seurat_clusters.tsv" --out "$out" --threads "$t"
        same "d$t" "$out" "$ref" cells.tsv sweep_stats.tsv bcmvn.tsv
        # the clustering of the singlets (doubletfinder.R after DoubletFinder), from singlets/
        out2=$scratch/r$t
        measure "r$t" "$out/singlets" "$out2" -- cluster --counts "$out/singlets" --preset workflow --export --out "$out2" --threads "$t"
        cp "$out2/nclusters.txt" "$run/r$t/nclusters.txt" 2>/dev/null
        cp "$out2/cluster_ids.txt" "$run/r$t/cluster_ids.txt" 2>/dev/null
        if [ "$t" = 32 ]; then
            # the 32-thread runs against the 1-thread runs (kept until here)
            same d32 "$out" "$scratch/d1" cells.tsv singlets/matrix.mtx.gz
            same r32 "$out2" "$scratch/r1" seurat_clusters.tsv metadata.tsv sct/corrected_counts.mtx.gz
            prune "$scratch/d1"; prune "$scratch/r1"; prune "$out"; prune "$out2"
        fi
    done
    ;;
doubletfinder_m15)
    input=$S/data/doubletfinder/$obj/input
    ref=$S/data/doubletfinder/$obj/runs/direct-production-sapphirerapids
    for t in 1 32; do
        out=$scratch/d$t
        out2=$scratch/r$t
        if want d; then
            measure "d$t" "$input" "$out" -- doubletfinder --counts "$input" --clusters "$input/seurat_clusters.tsv" --out "$out" --threads "$t"
            same "d$t" "$out" "$ref" cells.tsv sweep_stats.tsv bcmvn.tsv
        fi
        if want r; then
            measure "r$t" "$out/singlets" "$out2" -- cluster --counts "$out/singlets" --preset workflow --export --out "$out2" --threads "$t"
            cp "$out2/nclusters.txt" "$run/r$t/nclusters.txt" 2>/dev/null
            cp "$out2/cluster_ids.txt" "$run/r$t/cluster_ids.txt" 2>/dev/null
        fi
        # clustering on the fly: R's labels and levels, and so R's DoubletFinder files
        out3=$scratch/h$t
        if want h; then
            measure "h$t" "$input" "$out3" -- doubletfinder --counts "$input" --out "$out3" --threads "$t"
            same "h$t" "$out3" "$ref" cells.tsv sweep_stats.tsv bcmvn.tsv
            same "h$t" "$out3/clusters" "$input" seurat_clusters.tsv seurat_clusters_levels.txt
        fi
        # the whole rule in one process: the two-command route's files
        out4=$scratch/p$t
        if want p; then
            measure "p$t" "$input" "$out4" -- doubletfinder --counts "$input" --clusters "$input/seurat_clusters.tsv" --out "$out4" \
                --recluster --recluster-export --threads "$t"
            same "p$t" "$out4" "$ref" cells.tsv sweep_stats.tsv bcmvn.tsv
            if want d && want r; then
                same "p$t" "$out4" "$out" singlets/matrix.mtx.gz
                same "p$t" "$out4/singlets_clusters" "$out2" seurat_clusters.tsv metadata.tsv pca/embeddings.tsv neighbors/snn.mtx.gz \
                    sct/corrected_counts.mtx.gz sct/scale_data.npy counts/matrix.mtx.gz
            fi
        fi
        prune "$out"; prune "$out2"; prune "$out3"; prune "$out4"
    done
    ;;
scdblfinder)
    input=$S/data/doubletfinder/$obj/input
    ref=$S/data/scdblfinder/$obj/runs/direct-production-c1
    files=(cells.tsv table.tsv selected_features.tsv messages.tsv)
    for t in 1 32; do
        out=$scratch/s$t
        out2=$scratch/r$t
        out3=$scratch/p$t
        if want s; then
            measure "s$t" "$input" "$out" -- scdblfinder --counts "$input" --out "$out" --threads "$t"
            same "s$t" "$out" "$ref" "${files[@]}"
        fi
        if want r; then
            measure "r$t" "$out/singlets" "$out2" -- cluster --counts "$out/singlets" --preset workflow --export --out "$out2" --threads "$t"
            cp "$out2/nclusters.txt" "$run/r$t/nclusters.txt" 2>/dev/null
            cp "$out2/cluster_ids.txt" "$run/r$t/cluster_ids.txt" 2>/dev/null
        fi
        # the whole rule in one process: R's scDblFinder files, and the two-command route's clustering
        if want p; then
            measure "p$t" "$input" "$out3" -- scdblfinder --counts "$input" --out "$out3" --recluster --recluster-export --threads "$t"
            same "p$t" "$out3" "$ref" "${files[@]}"
            if want s && want r; then
                same "p$t" "$out3" "$out" singlets/matrix.mtx.gz
                same "p$t" "$out3/singlets_clusters" "$out2" seurat_clusters.tsv metadata.tsv pca/embeddings.tsv neighbors/snn.mtx.gz \
                    sct/corrected_counts.mtx.gz sct/scale_data.npy counts/matrix.mtx.gz
            fi
        fi
        prune "$out"; prune "$out2"; prune "$out3"
    done
    ;;
scdblfinder_xgb)
    input=$S/data/doubletfinder/$obj/input
    ref=$S/data/scdblfinder/$obj/runs/direct-production-c1
    files=(cells.tsv table.tsv selected_features.tsv messages.tsv)
    base=${SCRUST_BIN_BASE:-$B/bin/scrust-a92100a}
    VARIANTS=${VARIANTS:-a s}
    for t in 1 32; do
        out=$scratch/a$t
        out2=$scratch/s$t
        if want a; then
            test_bin=$BIN
            BIN=$base
            measure "a$t" "$input" "$out" -- scdblfinder --counts "$input" --out "$out" --threads "$t"
            BIN=$test_bin
            echo "variant_binary=$base sha256=$(sha256sum "$base" | cut -c1-16) $("$base" --version)" >> "$run/a$t/env.txt"
            same "a$t" "$out" "$ref" "${files[@]}"
        fi
        if want s; then
            measure "s$t" "$input" "$out2" -- scdblfinder --counts "$input" --out "$out2" --threads "$t"
            same "s$t" "$out2" "$ref" "${files[@]}"
            if want a; then
                same "s$t" "$out2" "$out" "${files[@]}" singlets/matrix.mtx.gz singlets/barcodes.tsv.gz singlets/features.tsv.gz
            fi
        fi
        prune "$out"; prune "$out2"
    done
    ;;
emptydrops)
    sample=${obj#filtered_seurat_emptydrops_}
    input=$(awk -F'\t' -v s="$sample" '$1 == s {print $3}' "$S/validation/emptydrops_panel.tsv")
    ref=$S/data/emptydrops/$sample/runs/direct-production-c1
    meta=$S/data/emptydrops/m32/panel/$sample/inprocess/run/cells_metadata.tsv
    [ -d "$input" ] && [ -d "$ref" ] && [ -f "$meta" ] || { echo "$obj: no input, R run or panel run" >&2; exit 2; }
    VARIANTS=${VARIANTS:-e c p}
    # emptyDrops' files against R's direct run (scrust validate emptydrops: the table, the ambient profile, the
    # summary's result and cells/), into same.txt as one line
    validate_ref() {
        if "$BIN" validate emptydrops --candidate "$2" --reference "$ref" > "$run/$1/validate.txt" 2>&1; then
            echo "validate emptydrops --reference: identical" >> "$run/$1/same.txt"
        else
            echo "validate emptydrops --reference: DIFFERENT" >> "$run/$1/same.txt"
            status=1
        fi
        echo "  vs $ref: $(tail -n 1 "$run/$1/same.txt")"
    }
    clustering=(seurat_clusters.tsv seurat_clusters_levels.txt metadata.tsv nclusters.txt cluster_ids.txt pca/embeddings.tsv
                neighbors/snn.mtx.gz sct/corrected_counts.mtx.gz sct/scale_data.npy counts/matrix.mtx.gz rna_logcounts.mtx.gz)
    for t in 1 32; do
        out=$scratch/e$t
        out2=$scratch/c$t
        out3=$scratch/p$t
        if want e; then
            measure "e$t" "$input" "$out" -- emptydrops --raw "$input" --out "$out" --threads "$t"
            validate_ref "e$t" "$out"
        fi
        if want c; then
            measure "c$t" "$out/cells" "$out2" -- cluster --counts "$out/cells" --preset workflow --percent-mt --log-norm-counts \
                --metadata "$meta" --export --out "$out2" --threads "$t"
            cp "$out2/nclusters.txt" "$run/c$t/nclusters.txt" 2>/dev/null
            cp "$out2/cluster_ids.txt" "$run/c$t/cluster_ids.txt" 2>/dev/null
        fi
        if want p; then
            measure "p$t" "$input" "$out3" -- emptydrops --raw "$input" --out "$out3" --cluster --cluster-export --sample "$sample" --threads "$t"
            validate_ref "p$t" "$out3"
            if want e && want c; then
                same "p$t" "$out3" "$out" emptydrops.tsv.gz ambient.tsv cells/matrix.mtx.gz cells/barcodes.tsv.gz cells/features.tsv.gz
                same "p$t" "$out3/cells_clusters" "$out2" "${clustering[@]}"
            fi
        fi
        prune "$out"; prune "$out2"; prune "$out3"
    done
    ;;
decontx)
    r=${obj#decontx_raw_}
    col() { awk -F'\t' -v r="$r" -v c="$1" 'NR == 1 { for (k = 1; k <= NF; k++) n[$k] = k } $1 == r { print $(n[c]) }' "$S/validation/decontx_panel.tsv"; }
    filtered=$(col filtered)
    # the emptyDrops arm's filtered matrices are named relative to the pipeline's checkout (read in place)
    case $filtered in /*) ;; *) filtered=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/$filtered ;; esac
    raw=$(col raw)
    labels=$S/data/decontx/$r/export/base/labels.tsv
    ref=$S/data/decontx/$r/runs/direct-production-c1
    [ -d "$filtered" ] && [ -d "$raw" ] && [ -f "$labels" ] && [ -d "$ref" ] || { echo "$obj: no input, labels or R run" >&2; exit 2; }
    VARIANTS=${VARIANTS:-d u c p}
    validate_ref() {
        if "$BIN" validate decontx --candidate "$2" --reference "$ref" > "$run/$1/validate.txt" 2>&1; then
            echo "validate decontx --reference: identical" >> "$run/$1/same.txt"
        else
            echo "validate decontx --reference: DIFFERENT" >> "$run/$1/same.txt"
            status=1
        fi
        echo "  vs $ref: $(tail -n 1 "$run/$1/same.txt")"
    }
    decontx_files=(contamination.tsv phi.tsv.gz eta.tsv.gz loglik.txt decontaminated_unrounded/matrix.mtx.gz
                   decontaminated/matrix.mtx.gz decontaminated/barcodes.tsv.gz decontaminated/features.tsv.gz)
    clustering=(seurat_clusters.tsv seurat_clusters_levels.txt metadata.tsv nclusters.txt cluster_ids.txt pca/embeddings.tsv
                neighbors/snn.mtx.gz sct/corrected_counts.mtx.gz sct/scale_data.npy counts/matrix.mtx.gz)
    given=(decontx --counts "$filtered" --clusters "$labels" --raw "$raw")
    ins="$filtered;$raw;$labels"
    for t in 1 32; do
        out=$scratch/d$t
        outu=$scratch/u$t
        out2=$scratch/c$t
        out3=$scratch/p$t
        if want d; then
            measure "d$t" "$ins" "$out" -- "${given[@]}" --out "$out" --threads "$t"
            validate_ref "d$t" "$out"
        fi
        if want u; then
            measure "u$t" "$ins" "$outu" -- "${given[@]}" --umap --out "$outu" --threads "$t"
            validate_ref "u$t" "$outu"
            prune "$outu"
        fi
        if want c; then
            measure "c$t" "$out/decontaminated" "$out2" -- cluster --counts "$out/decontaminated" --preset workflow --percent-mt \
                --export --out "$out2" --threads "$t"
            cp "$out2/nclusters.txt" "$run/c$t/nclusters.txt" 2>/dev/null
            cp "$out2/cluster_ids.txt" "$run/c$t/cluster_ids.txt" 2>/dev/null
        fi
        if want p; then
            measure "p$t" "$ins" "$out3" -- "${given[@]}" --cluster --cluster-export --out "$out3" --threads "$t"
            validate_ref "p$t" "$out3"
            if want d && want c; then
                same "p$t" "$out3" "$out" "${decontx_files[@]}"
                same "p$t" "$out3/decontaminated_clusters" "$out2" "${clustering[@]}"
            fi
        fi
        prune "$out"; prune "$out2"; prune "$out3"
    done
    ;;
soupx)
    r=${obj#soupx_}
    col() { awk -F'\t' -v r="$r" -v c="$1" 'NR == 1 { for (k = 1; k <= NF; k++) n[$k] = k } $1 == r { print $(n[c]) }' "$S/validation/soupx_panel.tsv"; }
    filtered=$(col filtered)
    # the emptyDrops arm's filtered matrices are named relative to the pipeline's checkout (read in place)
    case $filtered in /*) ;; *) filtered=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing/$filtered ;; esac
    raw=$(col raw)
    labels=$S/data/decontx/$r/export/base/labels.tsv
    ref=$S/data/soupx/$r/runs/direct-production-c1
    SOUPX=$(realpath "${SCRUST_SOUPX_BIN:?set SCRUST_SOUPX_BIN to the pinned scrust-soupx}")
    SCRUST=$BIN
    [ -d "$filtered" ] && [ -d "$raw" ] && [ -f "$labels" ] && [ -d "$ref" ] || { echo "$obj: no input, labels or R run" >&2; exit 2; }
    echo "scrust-soupx=$SOUPX sha256=$(sha256sum "$SOUPX" | cut -c1-16) $("$SOUPX" --version 2>&1 | head -n 1)" >> "$run/env.txt"
    VARIANTS=${VARIANTS:-s c p}
    validate_ref() {
        if "$SOUPX" validate --out "$2" --reference "$ref" > "$run/$1/validate.txt" 2>&1; then
            echo "scrust-soupx validate --reference: identical" >> "$run/$1/same.txt"
        else
            echo "scrust-soupx validate --reference: DIFFERENT" >> "$run/$1/same.txt"
            status=1
        fi
        echo "  vs $ref: $(tail -n 1 "$run/$1/same.txt")"
    }
    soupx_files=(soup_profile.tsv markers.tsv estimates.tsv posterior.tsv metadata.tsv corrected_unrounded/matrix.mtx.gz
                 corrected/matrix.mtx.gz corrected/barcodes.tsv.gz corrected/features.tsv.gz)
    clustering=(seurat_clusters.tsv seurat_clusters_levels.txt metadata.tsv nclusters.txt cluster_ids.txt pca/embeddings.tsv
                neighbors/snn.mtx.gz sct/corrected_counts.mtx.gz sct/scale_data.npy counts/matrix.mtx.gz)
    given=(--counts "$filtered" --clusters "$labels" --raw "$raw")
    ins="$filtered;$raw;$labels"
    for t in 1 32; do
        out=$scratch/s$t
        out2=$scratch/c$t
        out3=$scratch/p$t
        if want s; then
            BIN=$SOUPX
            measure "s$t" "$ins" "$out" -- "${given[@]}" --out "$out" --threads "$t"
            BIN=$SCRUST
            echo "variant_binary=$SOUPX" >> "$run/s$t/env.txt"
            validate_ref "s$t" "$out"
        fi
        if want c; then
            measure "c$t" "$out/corrected" "$out2" -- cluster --counts "$out/corrected" --preset workflow --percent-mt \
                --export --out "$out2" --threads "$t"
            cp "$out2/nclusters.txt" "$run/c$t/nclusters.txt" 2>/dev/null
            cp "$out2/cluster_ids.txt" "$run/c$t/cluster_ids.txt" 2>/dev/null
        fi
        if want p; then
            BIN=$SOUPX
            measure "p$t" "$ins" "$out3" -- "${given[@]}" --cluster --cluster-export --scrust "$SCRUST" --out "$out3" --threads "$t"
            BIN=$SCRUST
            echo "variant_binary=$SOUPX (scrust cluster: $SCRUST)" >> "$run/p$t/env.txt"
            validate_ref "p$t" "$out3"
            if want s && want c; then
                same "p$t" "$out3" "$out" "${soupx_files[@]}"
                same "p$t" "$out3/corrected_clusters" "$out2" "${clustering[@]}"
            fi
        fi
        prune "$out"; prune "$out2"; prune "$out3"
    done
    ;;
*) echo "unknown tool $tool" >&2; exit 2 ;;
esac
rm -rf "$scratch"
echo "end=$(date -u +%Y-%m-%dT%H:%M:%SZ) status=$status" >> "$run/env.txt"
if [ "$status" = 0 ] && [ -e "$final" ]; then
    # VARIANTS: these variants replace the repeat's own; the record says which binary made which
    for v in "$run"/*/; do
        v=$(basename "$v")
        rm -rf "${final:?}/$v"
        mv "$run/$v" "$final/$v"
    done
    { echo "== variants ${VARIANTS} replaced (or added):"; cat "$run/env.txt"; } >> "$final/env_replaced.txt"
    rm -rf "$run"
elif [ "$status" = 0 ]; then
    mv "$run" "$final"
else
    echo "FAILED or differing outputs: kept in $run" >&2
fi
exit $status
