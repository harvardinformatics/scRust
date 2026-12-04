#!/bin/bash
# M18: every comparison of scDblFinder reference runs (validation/python/m18_compare_runs.py) for the
# given objects, from the repository's top directory. Reads no .rds; numpy only.
#   validation/slurm/m18_compare.sh <T|P|object> [...]
# Per object, when both runs exist (data/scdblfinder/<object>/runs/):
#   passivity-<profile>     direct-<profile>-c1 against instrumented-<profile>-c1
#   input-<profile>         direct-<profile>-c1 against rds_direct-<profile>-c1 (tier T)
#   kernel-direct           direct-portable-c1 against direct-production-c1
#   kernel-stages           instrumented-portable-c1 against instrumented-production-c1
#   threads-<profile>       direct-<profile>-c1 against direct-<profile>-c8
# Output: data/scdblfinder/compare/m18/<object>/<comparison>.tsv, and one summary line each in
# data/scdblfinder/compare/m18/summary.tsv (appended; the latest line per pair counts).
set -euo pipefail
py=(env PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m18_compare_runs.py)
objs=()
for a in "$@"; do
    case $a in
        T|P) mapfile -t -O "${#objs[@]}" objs < <(awk -F'\t' -v t="$a" 'NR > 1 && $2 == t { print $1 }' validation/scdblfinder_datasets.tsv) ;;
        *) objs+=("$a") ;;
    esac
done
out=data/scdblfinder/compare/m18
mkdir -p "$out"
cmp_pair() {  # object label a b
    local o=$1 l=$2 a=data/scdblfinder/$1/runs/$3 b=data/scdblfinder/$1/runs/$4
    [ -d "$a" ] && [ -d "$b" ] || return 0
    mkdir -p "$out/$o"
    line=$("${py[@]}" --a "$a" --b "$b" --label "$l" --tsv "$out/$o/$l.tsv")
    printf '%s\t%s\n' "$o" "$line" | tee -a "$out/summary.tsv"
}
for o in "${objs[@]}"; do
    for p in portable production; do
        cmp_pair "$o" "passivity-$p" "direct-$p-c1" "instrumented-$p-c1"
        cmp_pair "$o" "input-$p" "direct-$p-c1" "rds_direct-$p-c1"
        cmp_pair "$o" "threads-$p" "direct-$p-c1" "direct-$p-c8"
    done
    cmp_pair "$o" kernel-direct direct-portable-c1 direct-production-c1
    cmp_pair "$o" kernel-stages instrumented-portable-c1 instrumented-production-c1
done
