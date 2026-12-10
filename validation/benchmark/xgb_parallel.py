"""xgboost's training on --threads (branch xgb_parallel_dev): the timing table of run_rust.sbatch's
`scdblfinder_xgb` runs, the same harness and method as M26. Each repeat ran, on one 8480CL node, M26's
binary (variants a1, a32) and the binary under test (s1, s32); this script gives, per object and
variant, the medians over the repeats of the CPU seconds, wall seconds and peak (procmon.json: the run's
getrusage and wall), and of the training's own wall seconds (summary.json's phases: `classifier`, from
the end of `knn` to its end), and checks that every run exited 0 and that every compared file was
identical (same.txt).

    PYTHONNOUSERSITE=1 python3 -I validation/benchmark/xgb_parallel.py [--out data/benchmarks/xgb_parallel.tsv]

From the repository's top directory. Prints the markdown table for docs/benchmarks.md.
"""

import argparse
import glob
import json
import os
import statistics
import sys

S = os.path.realpath(os.environ.get("SCRUST_ROOT", os.getcwd()))
B = os.path.join(S, "data", "benchmarks")
TOOL = "scdblfinder_xgb"
OBJECTS = ["soupx_tenx_SRR18256555", "soupx_tenx_10xmousebrain", "soupx_emptydrops_4500871lane",
           "soupx_emptydrops_sscovelli", "cellbender_fromraw_ghirsutum2"]
VARIANTS = ["a1", "s1", "a32", "s32"]


def run_record(d):
    pm = json.load(open(os.path.join(d, "procmon.json")))
    ph = json.load(open(os.path.join(d, "summary.json")))["run"]["phases"]
    training = ph["classifier"]["elapsed_s"] - ph["knn"]["elapsed_s"]
    same = open(os.path.join(d, "same.txt")).read().splitlines()
    ok = pm["exit_code"] == 0 and same and all(l.endswith(": identical") for l in same)
    env = open(os.path.join(d, "env.txt")).read()
    return {"cpu_s": pm["rusage"]["cpu_s"], "wall_s": pm["wall_s"], "peak_gib": pm["rusage"]["maxrss_kib"] / 2**20,
            "training_s": training, "checks": len(same), "ok": ok, "cpu_model_ok": "8480CL" in env}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(B, "xgb_parallel.tsv"))
    a = ap.parse_args()
    rows = []
    bad = 0
    for obj in OBJECTS:
        for v in VARIANTS:
            recs = []
            for d in sorted(glob.glob(os.path.join(B, "runs", "rust", TOOL, obj, "rep*", v))):
                if ".partial." in d:
                    continue
                r = run_record(d)
                if not (r["ok"] and r["cpu_model_ok"]):
                    print("NOT OK: %s %s" % (d, r), file=sys.stderr)
                    bad += 1
                    continue
                recs.append(r)
            if not recs:
                continue
            med = {k: statistics.median(r[k] for r in recs) for k in ("cpu_s", "wall_s", "peak_gib", "training_s")}
            rows.append(dict(object=obj, variant=v, n=len(recs), checks=sum(r["checks"] for r in recs), **med,
                             **{k + "_min": min(r[k] for r in recs) for k in ("cpu_s", "wall_s", "training_s")},
                             **{k + "_max": max(r[k] for r in recs) for k in ("cpu_s", "wall_s", "training_s")}))
    keys = list(rows[0].keys()) if rows else []
    with open(a.out, "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in rows:
            f.write("\t".join(("%.3f" % r[k]) if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")
    by = {(r["object"], r["variant"]): r for r in rows}

    def g(x):
        return "{:,.0f}".format(x) if x >= 100 else ("%.1f" % x if x >= 10 else "%.2f" % x)

    print("| object | threads | M26 binary: CPU s / wall s / peak GiB | training s | this binary: CPU s / wall s / peak GiB | training s | wall: M26 ÷ this |")
    print("|---|---|---|---|---|---|---|")
    for obj in OBJECTS:
        for t in ("1", "32"):
            o, n = by.get((obj, "a" + t)), by.get((obj, "s" + t))
            if not (o and n):
                continue
            print("| %s | %s | %s / %s / %.2f | %s | %s / %s / %.2f | %s | %.1f× |" % (
                obj, t, g(o["cpu_s"]), g(o["wall_s"]), o["peak_gib"], g(o["training_s"]),
                g(n["cpu_s"]), g(n["wall_s"]), n["peak_gib"], g(n["training_s"]), o["wall_s"] / n["wall_s"]))
    print("runs: %d, not OK: %d" % (sum(r["n"] for r in rows), bad), file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
