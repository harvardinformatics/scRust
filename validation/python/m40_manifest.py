"""Milestone M40 (the gzip writer's worker pool, streamed reading, the committed fixtures gzipped; docs/PLAN.md A8;
docs/validation/m40.md): the manifest's section for M40's files (validation/manifest.toml), and the move of the M32 and
M39 benchmark runs' records that M40's re-runs replaced. From the repository's top directory:

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m40_manifest.py --repoint
  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m40_manifest.py > section.toml

--repoint rewrites validation/manifest.toml in place: run_rust.sbatch's VARIANTS re-measured every Rust variant of the
decontx and emptydrops benchmarks with scrust-2b7ba1a, replacing the run records of M32 and M39 under
data/benchmarks/runs/rust/{decontx,emptydrops}/. Those records were copied first to data/m40/before/runs/; an entry
whose file changed is pointed at its copy, after checking that the copy's SHA-256 is the entry's (the entry's hash,
size and milestone are kept, and its note says where it moved). An entry whose file is unchanged stays. It also
moves M24's entry for validation/scdblfinder_recluster_panel.tsv, which M25 extended to all 150 outputs (M25's entry
lists the committed file), to M24's version saved from git (git show 4dcaea4:<path> >
data/m40/superseded/scdblfinder_recluster_panel_m24.tsv), so that no path is listed twice.

The section lists, with milestone = "M40": the pinned binary; the byte checks against M39's panel and M32's
(validation/slurm/m40_bytes.sbatch), every file; the re-run benchmark records (run_rust.sbatch, VARIANTS); the
before/after table (validation/benchmark/m40_compare.py) and the saved tables of before; the two test jobs
(validation/slurm/m40_cargo_tests.sbatch); the fixture traces and lists; the logs. A file the manifest already lists
(a benchmark record the re-runs left unchanged, with an earlier milestone's entry) is not listed again. No new R runs.
"""

import glob
import hashlib
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m18_manifest import sha256, table  # noqa: E402

MILESTONE = "M40"
BIN = "scrust-2b7ba1a"
B = "data/benchmarks"
MANIFEST = "validation/manifest.toml"
OLD = "data/benchmarks/runs/rust/"
NEW = "data/m40/before/runs/"
M24_PATH = "validation/scdblfinder_recluster_panel.tsv"
M24_COPY = "data/m40/superseded/scdblfinder_recluster_panel_m24.tsv"


def entry(path, tool, **kv):
    items = [("path", path), ("sha256", sha256(path)), ("bytes", os.path.getsize(path)), ("tool", tool)]
    items += list(kv.items()) + [("milestone", MILESTONE)]
    return table("file", items)


def files(pattern):
    return sorted(f for f in glob.glob(pattern, recursive=True) if os.path.isfile(f) and ".partial." not in f)


def file_sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def repoint():
    txt = open(MANIFEST).read()
    parts = txt.split("\n[[file]]\n")
    moved = kept = 0
    for i in range(1, len(parts)):
        b = parts[i]
        if f'path = "{M24_PATH}"' in b and 'milestone = "M24"' in b:
            if file_sha(M24_COPY) != re.search(r'^sha256 = "(\w+)"$', b, re.M).group(1):
                sys.exit(f"{M24_COPY}: not the M24 entry's hash")
            b = b.replace(f'path = "{M24_PATH}"', f'path = "{M24_COPY}"', 1)
            b = re.sub(r'^note = "(.*)"$', lambda n: f'note = "{n.group(1)}; M40 saved this version from git (4dcaea4) and moved the entry here"',
                       b, count=1, flags=re.M)
            parts[i] = b
            continue
        m = re.search(r'^path = "(' + re.escape(OLD) + r'(?:decontx|emptydrops)/[^"]+)"$', b, re.M)
        if not m:
            continue
        p = m.group(1)
        want = re.search(r'^sha256 = "(\w+)"$', b, re.M).group(1)
        if os.path.exists(p) and file_sha(p) == want:
            kept += 1
            continue
        alt = NEW + p[len(OLD):]
        if not (os.path.exists(alt) and file_sha(alt) == want):
            sys.exit(f"{p}: changed, and no copy with its hash at {alt}")
        b = b.replace(f'path = "{p}"', f'path = "{alt}"', 1)
        why = f"moved by M40 from {p}, which M40's re-run with {BIN} replaced"
        if re.search(r'^note = "', b, re.M):
            b = re.sub(r'^note = "(.*)"$', lambda n: f'note = "{n.group(1)}; {why}"', b, count=1, flags=re.M)
        else:
            b = re.sub(r'^(milestone = .*)$', f'note = "{why}"\n\\1', b, count=1, flags=re.M)
        parts[i] = b
        moved += 1
    open(MANIFEST, "w").write("\n[[file]]\n".join(parts))
    print(f"{moved} entries moved to {NEW}, {kept} unchanged", file=sys.stderr)


def listed():
    return set(re.findall(r'^path = "([^"]+)"$', open(MANIFEST).read(), re.M))


def main():
    if "--repoint" in sys.argv:
        repoint()
        return
    print("# M40: the gzip writer's worker pool, allocation-free %.17g, streamed reading, the committed fixtures gzipped")
    print("# (docs/PLAN.md A8; docs/validation/m40.md) --")
    print("#")
    print("# Generated by validation/python/m40_manifest.py. The pinned binary; the byte checks against M39's and M32's runs;")
    print("# the re-run benchmark records (VARIANTS, scrust-2b7ba1a) and the before/after table; the test jobs; the fixture")
    print("# traces; the logs. The M32 and M39 entries of the records these re-runs replaced point at data/m40/before/runs/.")
    print()
    out = [entry(f"{B}/bin/{BIN}", "scio", role="build",
                 recipe="cargo build --release -p scrust (srun), m40_dev at 2b7ba1a",
                 note="the binary of M40's byte checks and benchmark re-runs")]
    for f in files("data/m40/bytes/**"):
        tool, run = f.split("/")[3:5]
        out.append(entry(f, tool, role="check", dataset=run, profile="production",
                         recipe=f"TOOL={tool} SCRUST_BIN={B}/bin/{BIN} sbatch validation/slurm/m40_bytes.sbatch",
                         note="outputs of M40's binary, compared byte for byte with M39's panel (decontX) or M32's (emptyDrops) in checks/"))
    for tool, vs in (("decontx", "d u c p"), ("emptydrops", "e c p")):
        for d in sorted(glob.glob(f"{B}/runs/rust/{tool}/*/rep*")):
            if ".partial." in d:
                continue
            obj, rep = d.split("/")[-2:]
            for f in files(f"{d}/env_replaced.txt"):
                out.append(entry(f, tool, role="run-record", dataset=obj, side="Rust", rep=rep, profile="production",
                                 recipe=f"SCRUST_BIN={B}/bin/{BIN} VARIANTS=\"{vs}\" validation/benchmark/submit_rust.sh {tool} 1 3 <objects> (run_rust.sbatch)"))
            for vd in sorted(glob.glob(f"{d}/*/")):
                v = vd.rstrip("/").split("/")[-1]
                for f in files(f"{vd}*"):
                    if f"{BIN}" not in open(f"{vd}env.txt").read():
                        continue
                    out.append(entry(f, tool, role="run-record", dataset=obj, side="Rust", rep=rep, variant=v, profile="production",
                                     recipe=f"SCRUST_BIN={B}/bin/{BIN} VARIANTS=\"{vs}\" validation/benchmark/submit_rust.sh {tool} 1 3 <objects> (run_rust.sbatch)"))
    out.append(entry("data/m40/compare.tsv", "scio", role="benchmark",
                     recipe="validation/benchmark/m40_compare.py",
                     note="medians before (data/m40/before/runs) and after (data/benchmarks/runs/rust) per object and variant"))
    for f in files("data/m40/before/*.tsv") + files("data/m40/before/*.md"):
        out.append(entry(f, "scio", role="benchmark", recipe=f"cp {B}/{os.path.basename(f)} data/m40/before/",
                         note="the benchmark's tables as they were before M40's re-runs"))
    for f in files("data/m40/cargo_tests/**"):
        out.append(entry(f, "scio", role="check", recipe="sbatch validation/slurm/m40_cargo_tests.sbatch",
                         note="cargo test --workspace, debug and release"))
    for f in (files("data/m40/trace_*.txt") + files("data/m40/opened_*.txt") + files("data/m40/fixtures_*.txt")):
        out.append(entry(f, "scio", role="check", recipe="validation/m40_trace_fixtures.sh <out> (srun)",
                         note="which committed fixtures the tests open, before and after the gzip"))
    for f in files("data/m40/logs/*"):
        out.append(entry(f, "scio", role="run-record",
                         recipe="validation/slurm/m40_bytes.sbatch" if "bytes" in f
                         else "validation/slurm/m40_cargo_tests.sbatch" if "cargo" in f
                         else "validation/m40_trace_fixtures.sh"))
    have = listed()
    out = [e for e in out if re.search(r'^path = "([^"]+)"$', e, re.M).group(1) not in have]
    sys.stdout.write("\n".join(out))


if __name__ == "__main__":
    main()
