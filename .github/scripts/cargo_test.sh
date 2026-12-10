#!/bin/bash
# CI's test step (.github/workflows/tests.yml): `cargo test --workspace --locked --no-fail-fast [args]`.
# If a test binary dies on a signal (a crash in native code gives no Rust backtrace: an intermittent
# SIGSEGV in cluster's m11_chain on GitHub's runners, 2026-12-09), the binary is run again under gdb,
# from its package's directory as cargo runs it, up to $GDB_TRIES times (30) until it dies again, and
# every thread's backtrace is printed. The step's exit status is cargo's.
#   .github/scripts/cargo_test.sh [--release]
set -uo pipefail
log=$(mktemp)
cargo test --workspace --locked --no-fail-fast "$@" 2>&1 | tee "$log"
status=${PIPESTATUS[0]}
[ "$status" -eq 0 ] && exit 0

# cargo's report of each failed binary: "to rerun pass `-p <package> --test <name>`" (or --lib),
# then "process didn't exit successfully: `<path>` (signal: <n>, ...)" for those killed by a signal
crashed=$(awk '
    /to rerun pass `-p / { match($0, /`-p [^ `]+/); pkg = substr($0, RSTART + 4, RLENGTH - 4) }
    /process didn.t exit successfully: `[^`]*` \(signal: / {
        match($0, /`[^`]*`/); bin = substr($0, RSTART + 1, RLENGTH - 2); sub(/ .*/, "", bin)
        print pkg "\t" bin
    }' "$log" | sort -u)
[ -n "$crashed" ] || exit "$status"
command -v gdb > /dev/null || { echo "a test binary died on a signal, but gdb is not installed" >&2; exit "$status"; }
root=$PWD
while IFS=$'\t' read -r pkg bin; do
    dir=$root
    [ -n "$pkg" ] && [ -d "$root/crates/$pkg" ] && dir=$root/crates/$pkg
    echo "::group::gdb: $bin (package ${pkg:-?}), up to ${GDB_TRIES:-30} runs until it dies again"
    caught=0
    for i in $(seq 1 "${GDB_TRIES:-30}"); do
        (cd "$dir" && gdb -q -batch -ex "set pagination off" -ex "set print thread-events off" \
            -ex "handle SIGPIPE nostop noprint pass" -ex run -ex "info registers rip" -ex "thread apply all bt 60" \
            --args "$bin") > "$log.gdb" 2>&1
        if grep -q "received signal" "$log.gdb"; then
            echo "run $i under gdb: died again"
            cat "$log.gdb"
            caught=1
            break
        fi
        grep -q "ptrace\|Operation not permitted" "$log.gdb" && { cat "$log.gdb"; echo "gdb cannot trace here"; break; }
    done
    [ $caught = 1 ] || echo "no crash in ${GDB_TRIES:-30} runs under gdb (last run's output below)"
    [ $caught = 1 ] || tail -n 20 "$log.gdb"
    echo "::endgroup::"
done <<< "$crashed"
exit "$status"
