"""Milestone M19 (docs/PLAN.md D5, Q0): the arguments of the pbinom() calls scDblFinder's cxds2 makes, taken
from M18's instrumented runs, for validation/R/q0_vectors.R. From the repository's top directory:

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/q0_cxds_args.py \\
      > data/scdblfinder/q0/cxds_args.tsv

cxds2 (scDblFinder 1.24.10, R/misc.R) calls
  pbinom(as.matrix(obs) - 1, prob = prb, size = ncol(Bp), lower.tail = FALSE, log.p = TRUE)
with prb = outer(ps, 1 - ps) + t(outer(ps, 1 - ps)) over the 500 rows it keeps, and obs the co-expression counts.
Per object (each instrumented portable run: stages/q3_cxds_ps.npy, q3_cxds_obs.npy; the size is the number of real
cells, summary.json's n_cells), a deterministic sample of (i, j) pairs: every distinct obs value's first pair
(row-major; on objects with more than 800 distinct values, 800 of them spread over their range), the pairs with the smallest and largest ps products, and 1,200 more drawn with a fixed numpy seed.
Columns: object, size, i, j (0-based), ps[i] and ps[j] as IEEE-754 bit patterns (16 hex digits), obs[i, j].
"""

import glob
import json
import os
import struct
import sys

import numpy as np


def hx(v):
    return struct.pack(">d", float(v)).hex()


def main():
    print("# object\tsize\ti\tj\tps_i\tps_j\tobs")
    for d in sorted(glob.glob("data/scdblfinder/*/runs/instrumented-portable-c1")):
        obj = d.split("/")[2]
        st = os.path.join(d, "stages")
        ps = np.load(os.path.join(st, "q3_cxds_ps.npy"))
        obs = np.load(os.path.join(st, "q3_cxds_obs.npy"))
        size = json.load(open(os.path.join(d, "summary.json")))["result"]["n_cells"]
        n = len(ps)
        assert obs.shape == (n, n) and np.all(obs == np.round(obs))
        picks = []
        flat = obs.ravel()
        _, first = np.unique(flat, return_index=True)
        if len(first) > 800:  # every distinct value on small objects; 800 spread over the range on large ones
            first = first[np.unique(np.linspace(0, len(first) - 1, 800).round().astype(int))]
        picks += [divmod(int(k), n) for k in first]
        prod = np.outer(ps, 1 - ps)
        prod = prod + prod.T
        for k in (np.argmin(prod), np.argmax(prod)):
            picks.append(divmod(int(k), n))
        rng = np.random.default_rng(19)
        picks += [(int(i), int(j)) for i, j in zip(rng.integers(0, n, 1200), rng.integers(0, n, 1200))]
        seen = set()
        for i, j in picks:
            if (i, j) in seen:
                continue
            seen.add((i, j))
            sys.stdout.write(f"{obj}\t{size}\t{i}\t{j}\t{hx(ps[i])}\t{hx(ps[j])}\t{int(obs[i, j])}\n")


if __name__ == "__main__":
    main()
