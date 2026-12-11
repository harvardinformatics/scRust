#!/bin/bash
# Milestone M30 (emptyDrops): `scrust emptydrops` on tiers T and P (docs/PLAN.md E4, E5), each object's raw matrix
# read in place, then `scrust validate emptydrops` against M27's direct R runs in both profiles
# (data/emptydrops/<object>/runs/direct-{portable,production}-c1/) and against the workflow's saved
# <sample>_emptydrops_filtered_matrix/ (read-only, in the pipeline's checkout). Each object runs at --threads 8 and
# at --threads 1, and the two outputs' files are compared byte for byte (summary.json's result section too). No
# BLAS is involved, so the kernel does not matter; env.sh's is used. From the repository's top directory:
#   sbatch validation/slurm/m30_tiers.sbatch
# Output: data/emptydrops/m30/tiers/<job id>/<object>/{t8,t1}/ (the outputs), validate_<profile>.json, time_t8.txt,
# time_t1.txt, and tiers.tsv (one row per object: the checks, the time and peak RSS at both thread counts).
#
#SBATCH --job-name=scrust-m30-tiers
#SBATCH -A informatics
#SBATCH --partition=shared
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-04:00:00
#SBATCH --output=data/emptydrops/logs/m30/%x-%j.log

set -uo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
source ./env.sh
PIPE=/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing
out=data/emptydrops/m30/tiers/${SLURM_JOB_ID:-$$}
mkdir -p "$out"
cargo build --release -p scrust 2>&1 | tail -2
bin=target/release/scrust
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD) dirty=$(git status --porcelain | wc -l) $(rustc --version)"
printf 'object\tportable\tproduction\tsaved\tthreads_identical\tcells\tt8_s\tt8_rss_kib\tt1_s\tt1_rss_kib\n' > "$out/tiers.tsv"
status=0
for obj in test SRR18256555 sc109 10xmousebrain sscovelli amellifera ghirsutum2; do
    runs=data/emptydrops/$obj/runs
    raw=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"]["raw"])' "$runs/direct-portable-c1/summary.json")
    if [ "$obj" = test ]; then
        saved=$PIPE/tests/reference_outputs/testdata/results/emptydrops/test_emptydrops_filtered_matrix
    else
        saved=$PIPE/$(awk -F'\t' -v s="$obj" '$1==s{print $5}' validation/emptydrops_panel.tsv)
    fi
    d=$out/$obj
    mkdir -p "$d"
    for t in 8 1; do
        /usr/bin/time -v "$bin" emptydrops --raw "$raw" --out "$d/t$t" --threads $t > "$d/time_t$t.txt" 2>&1 || status=1
    done
    res=()
    for profile in portable production; do
        if "$bin" validate emptydrops --reference "$runs/direct-$profile-c1" --candidate "$d/t8" --json "$d/validate_$profile.json" > "$d/validate_$profile.txt" 2>&1; then
            res+=(pass)
        else
            res+=(FAIL); status=1
        fi
    done
    if "$bin" validate emptydrops --saved "$saved" --candidate "$d/t8" --json "$d/validate_saved.json" > "$d/validate_saved.txt" 2>&1; then
        res+=(pass)
    else
        res+=(FAIL); status=1
    fi
    same=yes
    for f in emptydrops.tsv.gz ambient.tsv cells/matrix.mtx.gz cells/barcodes.tsv.gz cells/features.tsv.gz; do
        cmp -s "$d/t8/$f" "$d/t1/$f" || same=no
    done
    python3 -I -c 'import json,sys; a,b=(json.load(open(p))["result"] for p in sys.argv[1:]); sys.exit(a!=b)' "$d/t8/summary.json" "$d/t1/summary.json" || same=no
    [ "$same" = yes ] || status=1
    cells=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["result"]["n_cells"])' "$d/t8/summary.json")
    tm() { sed -n 's/.*Elapsed (wall clock) time (h:mm:ss or m:ss): //p' "$1" | awk -F: '{s=0; for(i=1;i<=NF;i++) s=s*60+$i; print s}'; }
    rss() { sed -n 's/.*Maximum resident set size (kbytes): //p' "$1"; }
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$obj" "${res[0]}" "${res[1]}" "${res[2]}" "$same" "$cells" \
        "$(tm "$d/time_t8.txt")" "$(rss "$d/time_t8.txt")" "$(tm "$d/time_t1.txt")" "$(rss "$d/time_t1.txt")" >> "$out/tiers.tsv"
    tail -n 1 "$out/tiers.tsv"
    grep -h "scrust emptydrops:" "$d/time_t8.txt"
done
column -t "$out/tiers.tsv"
exit $status
