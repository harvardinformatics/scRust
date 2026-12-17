#!/bin/bash
# M40: which committed fixtures (tests/fixtures/) the release tests open, from an strace of every test process.
# Run on a compute node (srun -A informatics -c 8 --mem 32G -t 60), from anywhere:
#   validation/m40_trace_fixtures.sh data/m40/trace_after.txt
# Writes <out> (each fixture path with how often it was opened, stat'ed or checked) and <out>.log (the tests' output).
# Used before and after M40 stored fixtures gzipped: every fixture opened before is opened after, as itself or as
# <file>.gz.
set -uo pipefail
cd "$(dirname "$0")/.."
source env.sh >/dev/null
out=$1
cargo test --workspace --release --no-run 2>&1 | tail -1
strace -f -qq -e signal=none -e trace=openat,open,newfstatat,statx,access -o "$out.raw" cargo test --workspace --release --no-fail-fast -- --test-threads=4 > "$out.log" 2>&1
echo "exit $?"
grep -o 'tests/fixtures/[^"]*' "$out.raw" | sort | uniq -c > "$out"
grep -c . "$out"
rm -f "$out.raw"
grep -E "^test result" "$out.log" | awk '{p+=$4;f+=$6} END {print "passed",p,"failed",f}'
