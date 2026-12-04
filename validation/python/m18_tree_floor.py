"""Milestone M18 (docs/PLAN.md D4's floor): the xgboost models of the two kernels' instrumented runs,
compared up to the PCs' signs.

Across OpenBLAS kernels irlba's PCs can change sign as well as in their last bits (q4_pca.npy). A
tree that splits on a sign-flipped PC then has the negated threshold and its two children swapped
(x < t against -x < -t), and xgboost numbers its nodes breadth-first, so the dumps differ while the
model is the same. This script parses every tree of every booster (the five CV boosters and the
final model of each training call: q6_train<k>_{cv<j>,final}_dump.txt, xgb.dump(with_stats =
TRUE)), flips the splits on the PCs whose sign differs (each PC's sign: the sign of its largest
|value| in each run's q4_pca.npy), and compares the trees node by node: the feature, the threshold
(text), the leaf values, the gains and the covers, and the default direction of each split on a
feature with missing values (R's `weighted` is NaN for some artificial doublets of
cellbender_fromraw_test); on a feature without missing values the default direction routes no row
and is left out.

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m18_tree_floor.py \\
      --a <portable instrumented run> --b <production instrumented run> [--label <object>] [--tsv <out>]

One row per booster: trees, trees identical up to the signs, nodes whose threshold, gain, cover or
leaf differs, and the largest relative difference of each.
"""

import argparse
import csv
import glob
import os
import re

import numpy as np

NODE = re.compile(r"^(\d+):\[(.+)<(\S+)\] yes=(\d+),no=(\d+),missing=(\d+),gain=(\S+),cover=(\S+)$")
LEAF = re.compile(r"^(\d+):leaf=(\S+),cover=(\S+)$")


def parse(path):
    trees, cur = [], None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("booster["):
            cur = {}
            trees.append(cur)
            continue
        m = NODE.match(line)
        if m:
            i, f, t, y, n, miss, g, c = m.groups()
            cur[int(i)] = ("split", f, t, int(y), int(n), int(miss), g, c)
            continue
        m = LEAF.match(line)
        if m:
            i, v, c = m.groups()
            cur[int(i)] = ("leaf", v, c)
            continue
        raise ValueError(f"{path}: unparsed line {line!r}")
    return trees


def neg(t):
    return t[1:] if t.startswith("-") else "-" + t


def canon(tree, flips, node=0):
    """The tree as a nested tuple, with each split on a flipped PC rewritten as on the negated PC."""
    n = tree[node]
    if n[0] == "leaf":
        return ("leaf", n[1], n[2])
    _, f, t, y, no, miss, g, c = n
    left, right = canon(tree, flips, y), canon(tree, flips, no)
    default_left = miss == y
    if f in flips:
        # -x < -t sends x > t left: the children swap, and so does the default direction
        t, left, right, default_left = neg(t), right, left, not default_left
    return ("split", f, t, default_left, g, c, left, right)


def strip_default(t, miss):
    """The tree without the default directions of the splits on features with no missing value
    (there the default direction xgboost learned never routes a row)."""
    if t[0] == "leaf":
        return t
    d = t[3] if t[1] in miss else None
    return ("split", t[1], t[2], d, t[4], t[5], strip_default(t[6], miss), strip_default(t[7], miss))


def diffs(a, b, acc, miss=frozenset()):
    if a[0] != b[0] or (a[0] == "split" and (a[1] != b[1] or (a[1] in miss and a[3] != b[3]))):
        acc["structure"] += 1
        return
    keys = (("value", 1), ("cover", 2)) if a[0] == "leaf" else (("threshold", 2), ("gain", 4), ("cover", 5))
    for k, i in keys:
        if a[i] != b[i]:
            if a[0] == "split" and k == "threshold" and a[i] == neg(b[i]):
                acc["threshold_sign"] += 1
            acc[k] += 1
            x, y = float(a[i]), float(b[i])
            d = abs(x - y) / max(abs(x), abs(y), 1e-300)
            acc[k + "_max_rel"] = max(acc[k + "_max_rel"], d)
    if a[0] == "split":
        diffs(a[6], b[6], acc, miss)
        diffs(a[7], b[7], acc, miss)


def signs(run):
    p = np.load(os.path.join(run, "stages", "q4_pca.npy"))
    idx = np.argmax(np.abs(p), axis=0)
    return np.sign(p[idx, np.arange(p.shape[1])])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--tsv")
    args = ap.parse_args()
    sa, sb = signs(args.a), signs(args.b)
    # the same PC as judged by each run's own largest value: flipped when the two signs differ
    pa = np.load(os.path.join(args.a, "stages", "q4_pca.npy"))
    pb = np.load(os.path.join(args.b, "stages", "q4_pca.npy"))
    flip = [np.abs(pa[:, j] + pb[:, j]).sum() < np.abs(pa[:, j] - pb[:, j]).sum() for j in range(pa.shape[1])]
    flips = {f"PC{j + 1}" for j, x in enumerate(flip) if x}
    # The CV boosters have no feature names (f<i>, i the column of q6_preds.npy); the final model's
    # are the columns' names.
    cols = open(os.path.join(args.a, "stages", "q6_preds_columns.txt")).read().splitlines()
    flips |= {f"f{i}" for i, c in enumerate(cols) if c in flips}
    # A split's default direction routes rows only when its feature has missing values: those
    # features' default directions are compared, the others' left out.
    P = np.load(os.path.join(args.a, "stages", "q6_preds.npy"))
    miss = {c for i, c in enumerate(cols) if np.isnan(P[:, i]).any()}
    miss |= {f"f{i}" for i, c in enumerate(cols) if c in miss}
    missing = ",".join(sorted(c for c in miss if not c.startswith("f"))) or "-"
    key = lambda t: strip_default(t, miss)
    rows = []
    for fa in sorted(glob.glob(os.path.join(args.a, "stages", "q6_train*_dump.txt"))):
        name = os.path.basename(fa)
        fb = os.path.join(args.b, "stages", name)
        if not os.path.exists(fb):
            continue
        ta, tb = parse(fa), parse(fb)
        acc = {k: 0 for k in ("structure", "value", "cover", "threshold", "threshold_sign", "gain")}
        acc.update({k + "_max_rel": 0.0 for k in ("value", "cover", "threshold", "gain")})
        same = 0
        for x, y in zip(ta, tb):
            cx, cy = canon(x, flips), canon(y, set())
            if key(cx) == key(cy):
                same += 1
            else:
                diffs(cx, cy, acc, miss)
        rows.append({"label": args.label, "booster": name.replace("_dump.txt", ""), "trees_a": len(ta),
                     "trees_b": len(tb), "trees_equal_up_to_sign": same, "missing_values": missing, "flipped_pcs": ",".join(sorted(flips)),
                     **acc})
    if args.tsv:
        with open(args.tsv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    n = sum(r["trees_a"] for r in rows)
    e = sum(r["trees_equal_up_to_sign"] for r in rows)
    print(f"{args.label}\tboosters={len(rows)}\ttrees={n}\tequal_up_to_sign={e}\tflipped={','.join(sorted(flips)) or '-'}")


if __name__ == "__main__":
    main()
