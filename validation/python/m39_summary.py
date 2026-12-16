"""Milestone M39: the summary of validation/slurm/m39_panel.sbatch's 60 runs (data/decontx/m39/panel/<run>/), for
docs/validation/decontx.md. From the repository's top directory (it reads small text files only; a login node is
enough):

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m39_summary.py [--tsv docs/validation/decontx_m39.tsv]

Prints the checks over the panel (saved, a_files, b_saved, f_base, f_decontx, manifests), the values compared, and
scrust's time and peak memory with --cluster --cluster-export against the workflow job's
(validation/decontx_panel.tsv), by tier and overall. With --tsv, one row per run, in the panel's order.
"""

import csv
import json
import os
import re
import statistics
import sys

PANEL = "validation/decontx_panel.tsv"
ROOT = "data/decontx/m39/panel"
LOGS = "data/decontx/logs/m39"
CHECKS = ("saved", "a_files", "b_saved", "f_base", "f_decontx", "manifests")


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


def section(text, name):
    i = text.find(f"-- {name}\n")
    if i < 0:
        return ""
    j = text.find("\n-- ", i + 1)
    return text[i:j if j > 0 else len(text)]


def main():
    tsv = sys.argv[sys.argv.index("--tsv") + 1] if "--tsv" in sys.argv else None
    with open(PANEL, newline="") as f:
        panel = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    logs = {}
    for log in sorted(os.listdir(LOGS)):
        if re.match(r"scrust-m39-panel-\d+_\d+\.log$", log):
            text = open(os.path.join(LOGS, log)).read()
            s = re.search(r"^status: (\S+) (PASS|FAIL)$", text, re.M)
            if s:
                logs[s.group(1)] = text
    rows = []
    for p in panel:
        run = p["run"]
        d = f"{ROOT}/{run}"
        if not os.path.isdir(f"{d}/checks") or run not in logs:
            rows.append({"run": run, "tier": p["tier"], "pass": "missing"})
            continue
        log = logs[run]
        saved = json.load(open(f"{d}/checks/saved.json"))
        a = json.load(open(f"{d}/checks/a_files.json"))
        b = json.load(open(f"{d}/checks/b_saved.json"))
        s = json.load(open(f"{d}/inprocess/run/summary.json"))
        res = s["result"]
        fb = re.search(r"clusters/ against the base labels: (\d+) and (\d+) cells, (\d+) differ", log)
        man = section(log, "manifests")
        ti, tw = time_v(f"{d}/time_inprocess.txt"), seconds(p["workflow_elapsed"])
        row = {
            "run": run, "tier": p["tier"], "cells": res["n_cells"], "features": res["n_features"], "K": res["K"],
            "iterations": res["iteration"], "dropped": res["rounded"]["dropped"], "clusters": res["cluster"]["n_clusters"],
            "saved": "identical" if saved["pass"] else "DIFFERS", "saved_values": sum(c["n"] for c in saved["checks"]),
            "a_files": "identical" if a["differing"] == 0 and a["files"] > 0 else "DIFFERS", "a_files_n": a["files"],
            "b_saved": "identical" if b["pass"] else "DIFFERS", "b_values": sum(c["compared"] for c in b["checks"]),
            "f_base": "identical" if fb and fb.group(3) == "0" and fb.group(1) == fb.group(2) else "DIFFERS",
            "f_decontx": "identical" if "f_decontx: identical" in log else "DIFFERS",
            "manifests": "pass" if man.count("\npass:") == 3 and "manifests: identical" in man else "FAIL",
            "workflow_job": p["workflow_job"], "workflow_node": p["workflow_node"],
            "workflow_wall_s": tw, "workflow_max_rss_kib": int(p["workflow_max_rss_kib"]),
            "threads": s["run"]["threads"], "wall_s": ti["wall_s"], "peak_rss_kib": ti["peak_kib"],
        }
        if row["dropped"] != int(p["dropped"]):
            row["saved"] = "DIFFERS"  # the cells dropped after rounding, against M33's record of the rerun
        row["pass"] = all(row[k] in ("identical", "pass") for k in CHECKS)
        row["speedup"] = tw / ti["wall_s"]
        row["memory_ratio"] = ti["peak_kib"] / row["workflow_max_rss_kib"]
        rows.append(row)
    done = [r for r in rows if r["pass"] != "missing"]
    print(f"{len(done)} of {len(rows)} runs; pass {sum(r['pass'] is True for r in done)}")
    for k in CHECKS:
        print(f"  {k}: " + ", ".join(f"{v} {sum(r[k] == v for r in done)}" for v in sorted({r[k] for r in done})))
    print(f"  saved values {sum(r['saved_values'] for r in done):,}; a_files files {sum(r['a_files_n'] for r in done):,}; "
          f"b_saved values {sum(r['b_values'] for r in done):,}")
    print(f"  cells {sum(r['cells'] for r in done):,}, dropped {sum(r['dropped'] for r in done)}, "
          f"K {min(r['K'] for r in done)}-{max(r['K'] for r in done)}, "
          f"iterations {min(r['iterations'] for r in done)}-{max(r['iterations'] for r in done)}")
    for tier in [None, "P", "F"]:
        rs = [r for r in done if tier is None or r["tier"] == tier]
        if not rs:
            continue
        sp, mr = [r["speedup"] for r in rs], [r["memory_ratio"] for r in rs]
        print(f"  {tier or 'all':4} n={len(rs):3}  time: workflow / scrust median {statistics.median(sp):.1f}x "
              f"(min {min(sp):.1f}x, max {max(sp):.1f}x); peak: scrust / workflow median {statistics.median(mr):.3f} "
              f"(max {max(mr):.3f}); scrust total {sum(r['wall_s'] for r in rs) / 3600:.2f} h, "
              f"workflow total {sum(r['workflow_wall_s'] for r in rs) / 3600:.2f} h")
    big = sorted(done, key=lambda r: -r["workflow_max_rss_kib"])[:5]
    print("  the five largest workflow peaks:")
    for r in big:
        print(f"    {r['run']:26} {r['cells']:7} cells  scrust {r['wall_s']:.0f} s, {r['peak_rss_kib'] / 1048576:.2f} GiB"
              f"  workflow {r['workflow_wall_s']:.0f} s, {r['workflow_max_rss_kib'] / 1048576:.2f} GiB")
    if tsv and done:
        keys = list(done[0].keys())
        with open(tsv, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(keys)
            for r in rows:
                w.writerow([(f"{r[k]:.4g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys])
    return 0 if all(r["pass"] is True for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
