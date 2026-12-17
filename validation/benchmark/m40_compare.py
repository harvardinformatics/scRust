"""Milestone M40: the benchmark's decontX and emptyDrops runs before M40 (M39's and M32's binaries, kept in
data/m40/before/runs/) against the same runs with M40's binary (data/benchmarks/runs/rust/, the variants
replaced by VARIANTS="d u c p" and "e c p"): per object and variant, the median over the three repeats of
the user and system CPU time, the voluntary context switches, the wall time and the peak memory (procmon's
rusage of each run).

Usage (from the repository's top directory):
  python -I validation/benchmark/m40_compare.py [--out data/m40/compare.tsv]
"""

import argparse
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BEFORE = ROOT / "data/m40/before/runs"
AFTER = ROOT / "data/benchmarks/runs/rust"
TOOLS = {"decontx": ["d1", "u1", "c1", "p1", "d32", "u32", "c32", "p32"],
         "emptydrops": ["e1", "c1", "p1", "e32", "c32", "p32"]}
FIELDS = ["utime_s", "stime_s", "nvcsw", "wall_s", "maxrss_gib"]


def usage(run: Path):
    p = run / "procmon.json"
    if not p.is_file():
        return None
    d = json.loads(p.read_text())
    r = d["rusage"]
    return {"utime_s": r["utime_s"], "stime_s": r["stime_s"], "nvcsw": r["nvcsw"], "wall_s": d["wall_s"],
            "maxrss_gib": r["maxrss_kib"] / 2**20}


def binary(run: Path) -> str:
    env = (run / "env.txt").read_text() if (run / "env.txt").is_file() else ""
    for w in env.split():
        if w.startswith("binary="):
            return Path(w[len("binary="):]).name
    return "?"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "data/m40/compare.tsv"))
    a = ap.parse_args()
    rows = []
    for tool, variants in TOOLS.items():
        for obj in sorted(p.name for p in (BEFORE / tool).iterdir()):
            for v in variants:
                pair = {}
                for side, base in (("before", BEFORE), ("after", AFTER)):
                    runs = sorted((base / tool / obj).glob(f"rep[0-9]/{v}"))
                    got = [u for u in (usage(r) for r in runs) if u]
                    if not got:
                        continue
                    pair[side] = ({f: statistics.median(u[f] for u in got) for f in FIELDS}, len(got),
                                  ",".join(sorted({binary(r) for r in runs})))
                if len(pair) == 2:
                    (b, nb, bb), (c, nc, cb) = pair["before"], pair["after"]
                    rows.append([tool, obj, v, nb, nc, bb, cb] + [f"{b[f]:.4g}\t{c[f]:.4g}" for f in FIELDS])
    head = ["tool", "object", "variant", "n_before", "n_after", "binary_before", "binary_after"]
    head += [f"{f}_{s}" for f in FIELDS for s in ("before", "after")]
    text = "\t".join(head) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows)
    Path(a.out).write_text(text)
    print(f"{len(rows)} rows -> {a.out}")


if __name__ == "__main__":
    main()
