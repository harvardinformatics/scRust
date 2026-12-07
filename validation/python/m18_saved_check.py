"""Milestone M18's deferred parts (docs/PLAN.md D4, D5, D6): the checks against the workflow's saved
scDblFinder outputs, from the files on disk (reads no .rds). From the repository's top directory:

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m18_saved_check.py \\
      --tsv docs/validation/scdblfinder_m18_saved.tsv

Rows (column "check"):
  input_counts   every exported object (data/scdblfinder/<object>/export/<kind>/input_check.json): the
                 input .rds's RNA counts against the export M18's reference runs read
                 (data/doubletfinder/<object>/input), identical slot for slot
  export         every exported object: its kept cells, doublets, whether the singlets' RNA counts equal
                 the input's restricted to the kept cells, and (rerun only) whether the logged doublet
                 count agrees with the saved object
  saved_rna      each direct RNA-route run of tier T and P (data/scdblfinder/<object>/runs/direct-*):
                 its singlets and doublets (barcodes, in order) against the saved output (tier T: the test
                 references remade after the fix; tier P: the rerun's), and on tier P scDblFinder's
                 messages against those in the job's log, line for line
  saved_sct      each SCT-route direct run of tier T (runs/sct_direct-*) against the test references saved
                 before the fix (singlets and doublets)
"""

import argparse
import csv
import glob
import json
import os


def read_cells(path):
    """barcode -> class, in order, from a cells.tsv (the runs' or an export's)."""
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        return [(row["barcode"], row["scDblFinder.class"]) for row in r]


def lines(path):
    with open(path) as f:
        return f.read().splitlines()


def run_messages(run):
    return [m.split("\t", 1)[1] for m in lines(os.path.join(run, "messages.tsv")) if m.startswith("message\t")]


def compare_run(run, export):
    cells = read_cells(os.path.join(run, "cells.tsv"))
    singlets = [b for b, c in cells if c == "singlet"]
    doublets = [b for b, c in cells if c == "doublet"]
    saved = [b for b, _ in read_cells(os.path.join(export, "saved", "cells.tsv"))]
    saved_d = lines(os.path.join(export, "saved", "doublets.txt"))
    row = {"run_singlets": len(singlets), "saved_singlets": len(saved), "run_doublets": len(doublets),
           "saved_doublets": len(saved_d), "singlets_equal": singlets == saved, "doublets_equal": doublets == saved_d}
    lj = os.path.join(export, "saved", "log.json")
    if os.path.exists(lj):
        log = json.load(open(lj))
        msgs = run_messages(run)
        row["messages_equal"] = msgs == log["messages"]
        row["messages_run"] = len(msgs)
        row["messages_log"] = len(log["messages"])
        s = json.load(open(os.path.join(run, "summary.json")))["result"]
        row["threshold_3_run"] = s["threshold_3"]
        row["threshold_3_log"] = log["threshold_3"]
    row["equal"] = row["singlets_equal"] and row["doublets_equal"] and row.get("messages_equal", True)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", required=True)
    args = ap.parse_args()
    tiers = {r["object"]: r["tier"] for r in csv.DictReader(open("validation/scdblfinder_datasets.tsv"), delimiter="\t")}
    panel = {r["object"]: r for r in csv.DictReader(open("validation/scdblfinder_panel.tsv"), delimiter="\t")}
    rows = []
    objs = list(tiers) + [o for o in panel if o not in tiers]
    for obj in objs:
        tier = tiers.get(obj, panel.get(obj, {}).get("tier", ""))
        for kind in ("rerun", "testref", "prefix_sct"):
            ex = f"data/scdblfinder/{obj}/export/{kind}"
            if not os.path.exists(os.path.join(ex, "saved", "saved.json")):
                continue
            ic = json.load(open(os.path.join(ex, "input_check.json")))
            rows.append({"check": "input_counts", "object": obj, "tier": tier, "kind": kind,
                         "equal": ic["identical"], "cells": ic["n_cells"], "features": ic["n_features"],
                         "nnz": ic["nnz"], "nnz_export": ic["nnz_export"],
                         "same_cells_in_order": ic["same_cells_in_order"],
                         "same_features_in_order": ic["same_features_in_order"]})
            sv = json.load(open(os.path.join(ex, "saved", "saved.json")))
            row = {"check": "export", "object": obj, "tier": tier, "kind": kind,
                   "equal": sv["equals_input_subset"], "cells": sv["n_input"], "saved_singlets": sv["n_kept"],
                   "saved_doublets": sv["n_doublets"], "singlets_equal_input_subset": sv["equals_input_subset"],
                   "log_doublets_agree": sv["log_doublets_agree"]}
            lj = os.path.join(ex, "saved", "log.json")
            if os.path.exists(lj):
                log = json.load(open(lj))
                row["threshold_3_log"] = log["threshold_3"]
                row["exclusions_log"] = ",".join(map(str, log["exclusions_per_round"]))
            rows.append(row)
        for run in sorted(glob.glob(f"data/scdblfinder/{obj}/runs/direct-*")) + sorted(glob.glob(f"data/scdblfinder/{obj}/runs/sct_direct-*")):
            name = os.path.basename(run)
            if ".partial" in name or not os.path.exists(os.path.join(run, "summary.json")):
                continue
            sct = name.startswith("sct_direct")
            kind = "prefix_sct" if sct else ("testref" if tier == "T" else "rerun")
            ex = f"data/scdblfinder/{obj}/export/{kind}"
            if not os.path.exists(os.path.join(ex, "saved", "saved.json")):
                continue
            rows.append({"check": "saved_sct" if sct else "saved_rna", "object": obj, "tier": tier, "kind": kind,
                         "run": name, **compare_run(run, ex)})
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(args.tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(rows)
    for c in ("input_counts", "export", "saved_rna", "saved_sct"):
        sel = [r for r in rows if r["check"] == c]
        print(f"{c}: {sum(1 for r in sel if r['equal'] is True)}/{len(sel)} equal")
        for r in sel:
            if r["equal"] is not True:
                print("   not equal:", r["object"], r.get("kind"), r.get("run", ""))


if __name__ == "__main__":
    main()
