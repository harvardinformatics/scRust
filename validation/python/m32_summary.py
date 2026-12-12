"""Milestone M32: the summary of validation/slurm/m32_panel.sbatch's 30 runs (data/emptydrops/m32/panel/<sample>/),
for docs/validation/emptydrops.md. From the repository's top directory (it reads small text files only; a login node
is enough):

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m32_summary.py [--tsv docs/validation/emptydrops_m32.tsv]

Prints the checks over the panel (saved, a_files, b_saved, b_object, manifests), the values compared, and scrust's
time and peak memory with --cluster --cluster-export against the workflow job's (validation/emptydrops_panel.tsv), by
tier and overall. With --tsv, one row per sample, in the panel's order.
"""

import csv
import json
import os
import re
import statistics
import sys

PANEL = "validation/emptydrops_panel.tsv"
ROOT = "data/emptydrops/m32/panel"


def seconds(t):
    """`/usr/bin/time`'s and sacct's [h:]mm:ss[.ss] as seconds."""
    s = 0.0
    for p in (float(x) for x in t.split(":")):
        s = s * 60 + p
    return s


def time_v(path):
    out = {}
    with open(path) as f:
        for line in f:
            k, _, v = line.strip().rpartition(": ")
            if k == "Elapsed (wall clock) time (h:mm:ss or m:ss)":
                out["wall_s"] = seconds(v)
            elif k == "Maximum resident set size (kbytes)":
                out["peak_kib"] = int(v)
    return out


def manifests_pass(log):
    text = open(log).read()
    i = text.find("-- manifests")
    part = text[i:text.find("\n--", i + 1) if text.find("\n--", i + 1) > 0 else len(text)]
    return part.count("\npass:") == 2 and "manifests: identical" in part


def main():
    tsv = sys.argv[sys.argv.index("--tsv") + 1] if "--tsv" in sys.argv else None
    with open(PANEL, newline="") as f:
        panel = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    logs = {}
    for log in sorted(os.listdir("data/emptydrops/logs/m32")):
        m = re.match(r"scrust-m32-panel-\d+_\d+\.log$", log)
        if m:
            text = open(os.path.join("data/emptydrops/logs/m32", log)).read()
            s = re.search(r"^status: (\S+) (PASS|FAIL)$", text, re.M)
            if s:
                logs[s.group(1)] = os.path.join("data/emptydrops/logs/m32", log)
    rows = []
    for p in panel:
        smp = p["sample"]
        d = f"{ROOT}/{smp}"
        if not os.path.isdir(f"{d}/checks"):
            rows.append({"sample": smp, "tier": p["tier"], "pass": "missing"})
            continue
        saved = json.load(open(f"{d}/checks/saved.json"))
        a = json.load(open(f"{d}/checks/a_files.json"))
        b = json.load(open(f"{d}/checks/b_saved.json"))
        o = json.load(open(f"{d}/checks/b_object.json"))
        s = json.load(open(f"{d}/inprocess/run/summary.json"))
        res = s["result"]
        logc = next(c["detail"] for c in o["checks"] if c["check"] == "RNA data layer")
        nnz = int(re.search(r"(\d+) entries saved", logc).group(1))
        ti, tw = time_v(f"{d}/time_inprocess.txt"), seconds(p["workflow_elapsed"])
        row = {
            "sample": smp, "tier": p["tier"], "barcodes": res["n_barcodes"], "tested": res["n_tested"],
            "cells": res["n_cells"], "clusters": res["cluster"]["n_clusters"],
            "saved": "identical" if saved["pass"] else "DIFFERS", "saved_values": sum(c["n"] for c in saved["checks"]),
            "a_files": "identical" if a["differing"] == 0 and a["files"] > 0 else "DIFFERS", "a_files_n": a["files"],
            "b_saved": "identical" if b["pass"] else "DIFFERS", "b_values": sum(c["compared"] for c in b["checks"]),
            "b_object": "identical" if o["identical"] else "DIFFERS", "b_object_values": res["n_cells"] * 6 + nnz,
            "manifests": ("pass" if manifests_pass(logs[smp]) else "FAIL") if smp in logs else "no log",
            "workflow_job": p["workflow_job"], "workflow_node": p["workflow_node"],
            "workflow_wall_s": tw, "workflow_max_rss_kib": int(p["workflow_max_rss_kib"]),
            "threads": s["run"]["threads"], "wall_s": ti["wall_s"], "peak_rss_kib": ti["peak_kib"],
        }
        row["pass"] = all(row[k] in ("identical", "pass") for k in ("saved", "a_files", "b_saved", "b_object", "manifests"))
        row["speedup"] = tw / ti["wall_s"]
        row["memory_ratio"] = ti["peak_kib"] / row["workflow_max_rss_kib"]
        rows.append(row)
    done = [r for r in rows if r["pass"] != "missing"]
    print(f"{len(done)} of {len(rows)} runs; pass {sum(r['pass'] is True for r in done)}")
    for k in ("saved", "a_files", "b_saved", "b_object", "manifests"):
        print(f"  {k}: " + ", ".join(f"{v} {sum(r[k] == v for r in done)}" for v in sorted({r[k] for r in done})))
    print(f"  saved values {sum(r['saved_values'] for r in done)}; a_files files {sum(r['a_files_n'] for r in done)}; "
          f"b_saved values {sum(r['b_values'] for r in done)}; b_object values {sum(r['b_object_values'] for r in done)}")
    print(f"  cells {sum(r['cells'] for r in done)} of {sum(r['barcodes'] for r in done)} barcodes "
          f"({sum(r['tested'] for r in done)} tested)")
    for tier in [None, "P", "F"]:
        rs = [r for r in done if tier is None or r["tier"] == tier]
        sp, mr = [r["speedup"] for r in rs], [r["memory_ratio"] for r in rs]
        print(f"  {tier or 'all':4} n={len(rs):3}  time: workflow / scrust median {statistics.median(sp):.1f}x "
              f"(min {min(sp):.1f}x, max {max(sp):.1f}x); peak: scrust / workflow median {statistics.median(mr):.3f} "
              f"(max {max(mr):.3f}); scrust total {sum(r['wall_s'] for r in rs) / 3600:.2f} h, "
              f"workflow total {sum(r['workflow_wall_s'] for r in rs) / 3600:.2f} h")
    big = sorted(done, key=lambda r: -r["workflow_max_rss_kib"])[:5]
    print("  the five largest workflow peaks:")
    for r in big:
        print(f"    {r['sample']:18} {r['cells']:7} cells  scrust {r['wall_s']:.0f} s, {r['peak_rss_kib'] / 1048576:.2f} GiB"
              f"  workflow {r['workflow_wall_s']:.0f} s, {r['workflow_max_rss_kib'] / 1048576:.2f} GiB")
    if tsv:
        keys = list(done[0].keys())
        with open(tsv, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(keys)
            for r in rows:
                w.writerow([(f"{r[k]:.4g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys])
    return 0 if all(r["pass"] is True for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
