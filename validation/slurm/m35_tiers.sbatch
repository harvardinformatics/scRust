#!/bin/bash
# Milestone M35 (decontX, the EM with the clusters given): `scrust decontx` on tiers T and P (docs/PLAN.md F4, F5),
# each run's filtered and raw matrices read in place (the paths M33's direct runs recorded) with the base object's
# labels (M33's export/base/labels.tsv), then `scrust validate decontx` against M33's direct R runs in both
# profiles (data/decontx/<run>/runs/direct-{portable,production}-c1/) and against the saved object's RNA counts
# (M33's export/input/). Each run goes at --threads 8 and at --threads 1, and the two outputs' files are compared
# byte for byte (summary.json's result section too). Then, without --raw, each run against M35's direct-nobg R run
# (background = NULL, portable profile), into <run>/nobg/ and tiers_nobg.tsv. No BLAS is involved, so the kernel does not matter; env.sh's
# is used. From the repository's top directory:
#   sbatch validation/slurm/m35_tiers.sbatch
# Output: data/decontx/m35/tiers/<job id>/<run>/{t8,t1}/ (the outputs), validate_<profile>.{json,txt},
# validate_saved.{json,txt}, time_t8.txt, time_t1.txt, and tiers.tsv (one row per run: the checks, the cells, K,
# the iterations, the dropped cells, the time and peak RSS at both thread counts).
#
#SBATCH --job-name=scrust-m35-tiers
#SBATCH -A informatics
#SBATCH --partition=sapphire
#SBATCH --exclude=holy8a32608,holy8a24102
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=0-03:00:00
#SBATCH --output=data/decontx/logs/m35/%x-%j.log

set -uo pipefail

source /n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq-preprocessing-analysis/results/_regen_mt/node_guard.sh

cd "${SCRUST_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
source ./env.sh
out=data/decontx/m35/tiers/${SLURM_JOB_ID:-$$}
mkdir -p "$out"
cargo build --release -p scrust 2>&1 | tail -2
bin=target/release/scrust
echo "host=$(hostname) cpu='$(lscpu | sed -n 's/^Model name: *//p')' commit=$(git rev-parse --short HEAD) dirty=$(git status --porcelain | wc -l) $(rustc --version)"
printf 'run\tportable\tproduction\tsaved\tthreads_identical\tcells\tK\titerations\tdropped\tt8_s\tt8_rss_kib\tt1_s\tt1_rss_kib\n' > "$out/tiers.tsv"
status=0
files="contamination.tsv phi.tsv.gz eta.tsv.gz loglik.txt"
for x in decontaminated_unrounded decontaminated; do files="$files $x/matrix.mtx.gz $x/barcodes.tsv.gz $x/features.tsv.gz"; done
for run in tenx_test emptydrops_test tenx_SRR18256555 emptydrops_10xmousebrain emptydrops_sscovelli tenx_amellifera tenx_ghirsutum2 tenx_opatagonica; do
    runs=data/decontx/$run/runs
    get() { python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"][sys.argv[2]])' "$runs/direct-production-c1/summary.json" "$1"; }
    filtered=$(get filtered)
    raw=$(get raw)
    labels=data/decontx/$run/export/base/labels.tsv
    d=$out/$run
    mkdir -p "$d"
    for t in 8 1; do
        /usr/bin/time -v "$bin" decontx --counts "$filtered" --raw "$raw" --clusters "$labels" --out "$d/t$t" --threads $t > "$d/time_t$t.txt" 2>&1 || status=1
    done
    res=()
    for profile in portable production; do
        if "$bin" validate decontx --reference "$runs/direct-$profile-c1" --candidate "$d/t8" --json "$d/validate_$profile.json" > "$d/validate_$profile.txt" 2>&1; then
            res+=(pass)
        else
            res+=(FAIL); status=1
        fi
    done
    if "$bin" validate decontx --saved "data/decontx/$run/export/input" --candidate "$d/t8" --json "$d/validate_saved.json" > "$d/validate_saved.txt" 2>&1; then
        res+=(pass)
    else
        res+=(FAIL); status=1
    fi
    "$bin" validate manifest --dir "$d/t8" > "$d/validate_manifest.txt" 2>&1 || { res[2]="${res[2]}+manifestFAIL"; status=1; }
    same=yes
    for f in $files; do
        cmp -s "$d/t8/$f" "$d/t1/$f" || same=no
    done
    python3 -I -c 'import json,sys; a,b=(json.load(open(p))["result"] for p in sys.argv[1:]); sys.exit(a!=b)' "$d/t8/summary.json" "$d/t1/summary.json" || same=no
    [ "$same" = yes ] || status=1
    facts=$(python3 -I -c 'import json,sys; r=json.load(open(sys.argv[1]))["result"]; print(r["n_cells"], r["K"], r["iteration"], r["rounded"]["dropped"], sep="\t")' "$d/t8/summary.json")
    tm() { sed -n 's/.*Elapsed (wall clock) time (h:mm:ss or m:ss): //p' "$1" | awk -F: '{s=0; for(i=1;i<=NF;i++) s=s*60+$i; print s}'; }
    rss() { sed -n 's/.*Maximum resident set size (kbytes): //p' "$1"; }
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$run" "${res[0]}" "${res[1]}" "${res[2]}" "$same" "$facts" \
        "$(tm "$d/time_t8.txt")" "$(rss "$d/time_t8.txt")" "$(tm "$d/time_t1.txt")" "$(rss "$d/time_t1.txt")" >> "$out/tiers.tsv"
    tail -n 1 "$out/tiers.tsv"
    grep -h "scrust decontx:" "$d/time_t8.txt"
done
# without a background (no --raw; decontX's default, M35): against the direct-nobg R runs, at 8 and 1 threads
printf 'run\tportable\tthreads_identical\tcells\tK\titerations\tdropped\tt8_s\tt8_rss_kib\tt1_s\tt1_rss_kib\n' > "$out/tiers_nobg.tsv"
for run in tenx_test emptydrops_test tenx_SRR18256555 emptydrops_10xmousebrain emptydrops_sscovelli tenx_amellifera tenx_ghirsutum2 tenx_opatagonica; do
    runs=data/decontx/$run/runs
    ref=$runs/direct-nobg-portable-c1
    [ -f "$ref/summary.json" ] || { echo "$run: no $ref"; status=1; continue; }
    filtered=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["run"]["filtered"])' "$ref/summary.json")
    d=$out/$run/nobg
    mkdir -p "$d"
    for t in 8 1; do
        /usr/bin/time -v "$bin" decontx --counts "$filtered" --clusters "data/decontx/$run/export/base/labels.tsv" --out "$d/t$t" --threads $t > "$d/time_t$t.txt" 2>&1 || status=1
    done
    if "$bin" validate decontx --reference "$ref" --candidate "$d/t8" --json "$d/validate_portable.json" > "$d/validate_portable.txt" 2>&1 \
        && "$bin" validate manifest --dir "$d/t8" > "$d/validate_manifest.txt" 2>&1; then res=pass; else res=FAIL; status=1; fi
    same=yes
    for f in $files; do cmp -s "$d/t8/$f" "$d/t1/$f" || same=no; done
    python3 -I -c 'import json,sys; a,b=(json.load(open(p))["result"] for p in sys.argv[1:]); sys.exit(a!=b)' "$d/t8/summary.json" "$d/t1/summary.json" || same=no
    [ "$same" = yes ] || status=1
    facts=$(python3 -I -c 'import json,sys; r=json.load(open(sys.argv[1]))["result"]; print(r["n_cells"], r["K"], r["iteration"], r["rounded"]["dropped"], sep="\t")' "$d/t8/summary.json")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$run" "$res" "$same" "$facts" \
        "$(tm "$d/time_t8.txt")" "$(rss "$d/time_t8.txt")" "$(tm "$d/time_t1.txt")" "$(rss "$d/time_t1.txt")" >> "$out/tiers_nobg.tsv"
    tail -n 1 "$out/tiers_nobg.tsv"
done
column -t "$out/tiers.tsv"
column -t "$out/tiers_nobg.tsv"
exit $status
