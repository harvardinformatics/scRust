"""Milestone M39: the decontX benchmark's tables (docs/benchmarks.md), from run_r.sbatch's and run_rust.sbatch's
`decontx` runs, with the harness's method (production profile, 8480CL nodes, inputs evicted, repeats 1-3, medians).

R runs the workflow's decontx.R as its rerun of 2026-12-03 ran it (validation/benchmark/workflow_decontx/, the
pipeline at eafeafe), on one CPU. Its phase marks (analyze.py's parse_r) give two parts:
  decontX alone      R's startup, its packages, the three reads (the filtered matrix, the base object's .rds, the raw
                     matrix), the labels, the background's subset and the decontx phase (set.seed, decontX, which
                     always computes its own UMAP); R writes nothing in this part (the object is written at the end)
  whole rule         the script without RunUMAP (the umap phase's CPU and wall time taken out, its peak left out)
Rust (one binary for every variant) at --threads 1 and 32:
  d   scrust decontx --clusters <the base labels> --raw <raw> (decontX alone, without its UMAP, which the workflow
      never uses)
  u   the same with --umap: decontX's UMAP too, the like for like for R's decontX call
  c   scrust cluster --counts <d's decontaminated/> --preset workflow --percent-mt --export
  p   scrust decontx --cluster --cluster-export: the whole rule in one process
  d + c: the rule as two commands (CPU and wall times added, the peak the larger)
Each run's CPU seconds, wall seconds and peak: R's from its marks and getrusage, Rust's from procmon.json (getrusage
and wall). Every run must have exited 0 and passed its checks (R: check.txt's clusters and dropped cells; Rust:
same.txt).

    PYTHONNOUSERSITE=1 python3 -I validation/benchmark/decontx_bench.py [--out data/benchmarks/decontx.tsv]

From the repository's top directory. Prints the markdown tables for docs/benchmarks.md.
"""

import argparse
import glob
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze  # noqa: E402  (parse_r: the R runs' phases)

S = os.path.realpath(os.environ.get("SCRUST_ROOT", os.getcwd()))
B = os.path.join(S, "data", "benchmarks")
TOOL = "decontx"
RUNS = ["tenx_SRR18256555", "tenx_ghirsutum2", "emptydrops_10xmousebrain", "tenx_opatagonica", "tenx_amellifera", "emptydrops_sscovelli"]
OBJECTS = ["decontx_raw_" + s for s in RUNS]
ALONE = {"startup", "packages", "read", "read_base_rds", "labels", "read_raw", "background", "decontx"}
READS = {"read", "read_base_rds", "read_raw"}
VARIANTS = ("d1", "u1", "c1", "p1", "d32", "u32", "c32", "p32")
KEYS = ("cpu_s", "wall_s", "peak_gib")


def r_record(d):
    env, pm, segs, whole, inputs = analyze.parse_r(d)
    chk = open(os.path.join(d, "check.txt")).read()
    ok = pm["exit_code"] == 0 and "nclusters: same" in chk and "dropped: same" in chk
    alone = [x for x in segs if x["phase"] in ALONE]
    rule = [x for x in segs if x["phase"] != "umap"]
    umap = [x for x in segs if x["phase"] == "umap"]

    def peak(xs):
        return max(x["rss_peak_kib"] for x in xs if x["rss_peak_kib"] == x["rss_peak_kib"]) / 2**20

    return {
        "ok": ok, "cpu_model_ok": "8480CL" in open(os.path.join(d, "env.txt")).read(),
        "alone": {"cpu_s": sum(x["cpu_s"] for x in alone), "wall_s": sum(x["wall_s"] for x in alone), "peak_gib": peak(alone)},
        "rule": {"cpu_s": whole["cpu_s"] - sum(x["cpu_s"] for x in umap), "wall_s": whole["wall_s"] - sum(x["wall_s"] for x in umap),
                 "peak_gib": peak(rule)},
        "whole": {"cpu_s": whole["cpu_s"], "wall_s": whole["wall_s"], "peak_gib": peak(segs)},
        "umap_cpu_s": sum(x["cpu_s"] for x in umap),
        "decontx_cpu_s": sum(x["cpu_s"] for x in segs if x["phase"] == "decontx"),
        "read_cpu_s": sum(x["cpu_s"] for x in segs if x["phase"] in READS),
    }


def rust_record(d):
    pm = json.load(open(os.path.join(d, "procmon.json")))
    sf = os.path.join(d, "same.txt")
    same = open(sf).read().splitlines() if os.path.exists(sf) else []
    ok = pm["exit_code"] == 0 and not any("DIFFERENT" in line for line in same)
    if os.path.basename(d)[0] in "dup" and not same:
        ok = False  # d, u and p are always checked against R's direct run
    return {"ok": ok, "cpu_model_ok": "8480CL" in open(os.path.join(d, "env.txt")).read(), "checks": len(same),
            "cpu_s": pm["rusage"]["cpu_s"], "wall_s": pm["wall_s"], "peak_gib": pm["rusage"]["maxrss_kib"] / 2**20}


def med(recs, key=None):
    vals = [r[key] if key else r for r in recs]
    return {k: statistics.median(v[k] for v in vals) for k in KEYS}


def g(x):
    return "{:,.0f}".format(x) if x >= 100 else ("%.1f" % x if x >= 10 else "%.2f" % x)


def gp(x):
    return "%.2f" % x if x < 10 else "%.1f" % x


def triple(m):
    return "%s / %s / %s" % (g(m["cpu_s"]), g(m["wall_s"]), gp(m["peak_gib"]))


def ratio(a, b):
    r = a / b
    return ("%.0f×" % r) if r >= 100 else ("%.1f×" % r if r < 10 else "%.0f×" % r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(B, "decontx.tsv"))
    a = ap.parse_args()
    bad, nruns, nchecks = 0, 0, 0
    rows = []
    res = {}
    for obj in OBJECTS:
        rr = []
        for d in sorted(glob.glob(os.path.join(B, "runs", "r", TOOL, obj, "rep*"))):
            if ".partial." in d or d.endswith("rep0"):
                continue
            r = r_record(d)
            if not (r["ok"] and r["cpu_model_ok"]):
                print("NOT OK: %s" % d, file=sys.stderr)
                bad += 1
                continue
            rr.append(r)
        nruns += len(rr)
        res[(obj, "R")] = rr
        for v in VARIANTS:
            recs = []
            for d in sorted(glob.glob(os.path.join(B, "runs", "rust", TOOL, obj, "rep*", v))):
                if ".partial." in d or os.sep + "rep0" + os.sep in d:
                    continue
                r = rust_record(d)
                if not (r["ok"] and r["cpu_model_ok"]):
                    print("NOT OK: %s %s" % (d, r), file=sys.stderr)
                    bad += 1
                    continue
                recs.append(r)
            nruns += len(recs)
            nchecks += sum(r["checks"] for r in recs)
            res[(obj, v)] = recs
        # the two commands, repeat by repeat (CPU and wall added, the larger peak)
        for t in ("1", "32"):
            two = []
            for e, c in zip(res[(obj, "d" + t)], res[(obj, "c" + t)]):
                two.append({"cpu_s": e["cpu_s"] + c["cpu_s"], "wall_s": e["wall_s"] + c["wall_s"], "peak_gib": max(e["peak_gib"], c["peak_gib"])})
            res[(obj, "two" + t)] = two
    with open(a.out, "w") as f:
        f.write("object\tside\tpart\tn\tcpu_s\twall_s\tpeak_gib\tcpu_s_min\tcpu_s_max\twall_s_min\twall_s_max\n")
        for obj in OBJECTS:
            parts = [("R", p, [r[p] for r in res[(obj, "R")]]) for p in ("alone", "rule", "whole")]
            parts += [("Rust", v, res[(obj, v)]) for v in ("d1", "u1", "c1", "two1", "p1", "d32", "u32", "c32", "two32", "p32")]
            for side, part, recs in parts:
                if not recs:
                    continue
                m = med(recs)
                f.write("\t".join([obj, side, part, str(len(recs))] + ["%.3f" % m[k] for k in KEYS] +
                                  ["%.3f" % fn(r[k] for r in recs) for k in ("cpu_s", "wall_s") for fn in (min, max)]) + "\n")
                rows.append((obj, side, part, m))
    M = {(o, p): m for o, s, p, m in rows}

    print("CPU s / wall s / peak GiB at one thread:\n")
    print("| object | R: decontX (with its UMAP) | Rust: decontX | R ÷ Rust: CPU · peak | Rust: with `--umap` | R ÷ `--umap`: CPU · peak |")
    print("|---|---|---|---|---|---|")
    for obj in OBJECTS:
        if (obj, "alone") not in M or (obj, "d1") not in M or (obj, "u1") not in M:
            continue
        ra, d, u = M[(obj, "alone")], M[(obj, "d1")], M[(obj, "u1")]
        print("| %s | %s | %s | %s · %s | %s | %s · %s |" % (
            obj, triple(ra), triple(d), ratio(ra["cpu_s"], d["cpu_s"]), ratio(ra["peak_gib"], d["peak_gib"]),
            triple(u), ratio(ra["cpu_s"], u["cpu_s"]), ratio(ra["peak_gib"], u["peak_gib"])))
    print("\nThe whole rule at one thread (CPU s / wall s / peak GiB):\n")
    print("| object | R: whole rule | Rust: two commands | Rust: one process | R ÷ one process: CPU · peak |")
    print("|---|---|---|---|---|")
    for obj in OBJECTS:
        if (obj, "rule") not in M or (obj, "p1") not in M or (obj, "two1") not in M:
            continue
        rr, two, p = M[(obj, "rule")], M[(obj, "two1")], M[(obj, "p1")]
        print("| %s | %s | %s | %s | %s · %s |" % (obj, triple(rr), triple(two), triple(p), ratio(rr["cpu_s"], p["cpu_s"]),
                                                ratio(rr["peak_gib"], p["peak_gib"])))
    print("\nAt 32 threads (CPU s / wall s / peak GiB):\n")
    print("| object | Rust: decontX | R ÷ Rust: wall | Rust: with `--umap` | R ÷ `--umap`: wall | Rust: one process | R ÷ one process: wall · peak |")
    print("|---|---|---|---|---|---|---|")
    for obj in OBJECTS:
        if (obj, "d32") not in M or (obj, "u32") not in M or (obj, "p32") not in M:
            continue
        ra, rr, d, u, p = M[(obj, "alone")], M[(obj, "rule")], M[(obj, "d32")], M[(obj, "u32")], M[(obj, "p32")]
        print("| %s | %s | %s | %s | %s | %s | %s · %s |" % (obj, triple(d), ratio(ra["wall_s"], d["wall_s"]), triple(u),
                                                         ratio(ra["wall_s"], u["wall_s"]), triple(p),
                                                         ratio(rr["wall_s"], p["wall_s"]), ratio(rr["peak_gib"], p["peak_gib"])))
    print("\nR's phases (medians, CPU s): the three reads, decontX (with its UMAP), RunUMAP (left out of the rule):\n")
    for obj in OBJECTS:
        rr = res[(obj, "R")]
        if rr:
            print("- %s: reads %.1f, decontX %.1f, RunUMAP %.1f, whole script %s" % (
                obj, statistics.median(r["read_cpu_s"] for r in rr), statistics.median(r["decontx_cpu_s"] for r in rr),
                statistics.median(r["umap_cpu_s"] for r in rr), triple(med(rr, "whole"))))
    print("\nruns: %d, Rust checks: %d, not OK: %d" % (nruns, nchecks, bad), file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
