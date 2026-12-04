"""Milestone M18 (docs/PLAN.md D4, D5): compares two scDblFinder reference runs of the same object
(validation/R/reference_scdblfinder.R or instrumented_scdblfinder.R; data/scdblfinder/<object>/runs/).

Used for:
  - passivity: an instrumented run against the direct run of the same profile and CPUs (every
    output byte-identical, summary.json's "result" equal);
  - the input's equivalence: the direct run on the workflow's .rds (rds_direct-*) against the
    direct run on the export (byte-identical);
  - the floor (D4): the portable (Haswell) against the production (SapphireRapids) kernel, and 1
    against several CPUs: which outputs differ, and, between two instrumented runs, by how much at
    each stage (Q1-Q8).

For every file present in both runs it reports one row: equal bytes or not; for .npy arrays of
the same shape, the number of differing values, the largest absolute difference and the largest
relative difference |a-b|/max(|a|,|b|) (columns of the PCA embeddings, irlba's u and v compared up
to sign, as the floor of Steps 1 and 2 did); for TSV tables, the rows and cells that differ and
the largest difference of the numeric cells; for the RNG checkpoints, whether each is equal.

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m18_compare_runs.py \\
      --a <run dir> --b <run dir> [--label <text>] [--tsv <rows.tsv>]
Prints a one-line summary; exit status 0 even when they differ (the TSV says how).
"""

import argparse
import csv
import hashlib
import json
import math
import os
import sys

import numpy as np

OUTPUTS = ["cells.tsv", "table.tsv", "selected_features.tsv", "messages.tsv", "messages_table.tsv"]
SIGNED = {"q4_pca.npy", "q4_irlba_u.npy", "q4_irlba_v.npy"}


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def npy_stats(name, a, b):
    if a.shape != b.shape or a.dtype != b.dtype:
        return {"n_diff": "shape", "max_abs": "", "max_rel": ""}
    if a.dtype.kind in "iu":
        d = a != b
        return {"n_diff": int(d.sum()), "max_abs": int(np.abs(a.astype(np.int64) - b.astype(np.int64)).max()) if d.any() else 0, "max_rel": ""}
    a = a.astype(np.float64)
    b = b.astype(np.float64)
    if name in SIGNED and a.ndim == 2:
        b = b.copy()
        for j in range(a.shape[1]):
            if np.abs(a[:, j] + b[:, j]).sum() < np.abs(a[:, j] - b[:, j]).sum():
                b[:, j] = -b[:, j]
    same = (a == b) | (np.isnan(a) & np.isnan(b))
    n = int((~same).sum())
    if n == 0:
        return {"n_diff": 0, "max_abs": 0.0, "max_rel": 0.0}
    diff = np.abs(a - b)[~same]
    den = np.maximum(np.abs(a), np.abs(b))[~same]
    rel = np.where(den > 0, diff / np.where(den > 0, den, 1), 0)
    return {"n_diff": n, "max_abs": float(np.nanmax(diff)), "max_rel": float(np.nanmax(rel))}


def tsv_stats(pa, pb):
    with open(pa) as f:
        ra = list(csv.reader(f, delimiter="\t"))
    with open(pb) as f:
        rb = list(csv.reader(f, delimiter="\t"))
    if len(ra) != len(rb) or (ra and ra[0] != rb[0]):
        return {"n_diff": "shape", "max_abs": "", "max_rel": ""}
    cells = rows = 0
    max_abs = max_rel = 0.0
    for x, y in zip(ra[1:], rb[1:]):
        if x == y:
            continue
        rows += 1
        for u, v in zip(x, y):
            if u == v:
                continue
            cells += 1
            try:
                fu, fv = float(u), float(v)
            except ValueError:
                max_abs = math.inf
                continue
            d = abs(fu - fv)
            max_abs = max(max_abs, d)
            m = max(abs(fu), abs(fv))
            if m > 0:
                max_rel = max(max_rel, d / m)
    return {"n_diff": cells, "rows_diff": rows, "max_abs": max_abs, "max_rel": max_rel}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--tsv")
    args = ap.parse_args()
    rows = []

    def add(stage, f, equal, **kw):
        r = {"label": args.label, "a": args.a, "b": args.b, "stage": stage, "file": f,
             "equal": equal, "n_diff": "", "rows_diff": "", "max_abs": "", "max_rel": ""}
        r.update({k: v for k, v in kw.items()})
        rows.append(r)

    for f in OUTPUTS:
        pa, pb = os.path.join(args.a, f), os.path.join(args.b, f)
        if not (os.path.exists(pa) and os.path.exists(pb)):
            continue
        eq = sha(pa) == sha(pb)
        add("output", f, eq, **({} if eq else tsv_stats(pa, pb)))
    ja = json.load(open(os.path.join(args.a, "summary.json")))["result"]
    jb = json.load(open(os.path.join(args.b, "summary.json")))["result"]
    keys = sorted(set(ja) | set(jb))
    for k in keys:
        if k.endswith("_sha256"):
            continue
        if ja.get(k) != jb.get(k):
            add("summary", k, False, n_diff=1, max_abs=f"{ja.get(k)} | {jb.get(k)}")
    add("summary", "result (all keys)", ja == jb)

    sa, sb = os.path.join(args.a, "stages"), os.path.join(args.b, "stages")
    if os.path.isdir(sa) and os.path.isdir(sb):
        for f in sorted(set(os.listdir(sa)) & set(os.listdir(sb))):
            pa, pb = os.path.join(sa, f), os.path.join(sb, f)
            stage = f.split("_")[0]
            if f in ("stages.json",):
                continue
            if f == "rng.tsv":
                with open(pa) as x, open(pb) as y:
                    ra = list(csv.DictReader(x, delimiter="\t"))
                    rb = list(csv.DictReader(y, delimiter="\t"))
                nd = sum(1 for u, v in zip(ra, rb) if u["sha256"] != v["sha256"]) + abs(len(ra) - len(rb))
                add("rng", f, nd == 0, n_diff=nd)
                continue
            eq = sha(pa) == sha(pb)
            if eq:
                add(stage, f, True)
            elif f.endswith(".npy"):
                add(stage, f, False, **npy_stats(f, np.load(pa), np.load(pb)))
            elif f.endswith(".tsv"):
                add(stage, f, False, **tsv_stats(pa, pb))
            else:
                add(stage, f, False)
        ka = json.load(open(os.path.join(sa, "stages.json")))["scalars"]
        kb = json.load(open(os.path.join(sb, "stages.json")))["scalars"]
        for st in sorted(set(ka) | set(kb)):
            for k in sorted(set(ka.get(st, {})) | set(kb.get(st, {}))):
                if ka.get(st, {}).get(k) != kb.get(st, {}).get(k):
                    add("scalar", f"{st}.{k}", False, n_diff=1,
                        max_abs=f"{ka.get(st, {}).get(k)} | {kb.get(st, {}).get(k)}")

    if args.tsv:
        os.makedirs(os.path.dirname(os.path.abspath(args.tsv)), exist_ok=True)
        cols = ["label", "a", "b", "stage", "file", "equal", "n_diff", "rows_diff", "max_abs", "max_rel"]
        with open(args.tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
    ndiff = sum(1 for r in rows if not r["equal"])
    outs = [r for r in rows if r["stage"] == "output"]
    print(f"{args.label}\toutputs_equal={all(r['equal'] for r in outs)}\tfiles_differing={ndiff}\tfiles={len(rows)}")


if __name__ == "__main__":
    sys.exit(main())
