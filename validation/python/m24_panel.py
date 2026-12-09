"""Milestones M24 and M25: the numbers FindClusters logged when the workflow's rerun re-clustered the singlets
of its scDblFinder outputs (M24: the five tier-P objects; M25: all 150), for compare_saved_clustering.py's
--panel. From the repository's top directory
(it reads text logs only; a login node is enough):

  PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m24_panel.py > validation/scdblfinder_recluster_panel.tsv

Reads every row of validation/scdblfinder_panel.tsv (the rerun's job logs, in the workflow's
repository, read only) with the same rules as validation/R/clustering_panel.R: exactly one optimizer
block; one line each for the nodes, the edges, the maximum modularity (as printed, %.4f) and the
communities; the singletons and final clusters from the singleton message, or 0 and the communities
without one. Writes the columns object, log and log_* that compare_saved_clustering.py reads, with
object named as the export (scdblfinder_rerun_<object>).
"""

import csv
import re
import sys

PIPELINE = "/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing"
PANEL = "validation/scdblfinder_panel.tsv"
COLUMNS = ["object", "log", "log_nodes", "log_edges", "log_max_modularity", "log_communities", "log_singletons",
           "log_final_clusters"]


def one(lines, pattern, what, path):
    hits = [m.group(1) for m in (re.fullmatch(pattern, l) for l in lines) if m]
    if len(hits) != 1:
        sys.exit(f"{path}: {len(hits)} lines with {what}")
    return hits[0]


def numbers(path):
    with open(path) as f:
        lines = f.read().splitlines()
    if sum(l.startswith("Modularity Optimizer version 1.3.0") for l in lines) != 1:
        sys.exit(f"{path}: not exactly one optimizer block")
    nodes = one(lines, r"Number of nodes: ([0-9]+)", "the nodes", path)
    edges = one(lines, r"Number of edges: ([0-9]+)", "the edges", path)
    q = one(lines, r"Maximum modularity in 10 random starts: ([0-9.]+)", "the modularity", path)
    comm = one(lines, r"Number of communities: ([0-9]+)", "the communities", path)
    sg = [m for m in (re.fullmatch(r"([0-9]+) singletons identified\. ([0-9]+) final clusters\.", l) for l in lines) if m]
    if len(sg) > 1:
        sys.exit(f"{path}: more than one singleton message")
    return [nodes, edges, q, comm, sg[0].group(1) if sg else "0", sg[0].group(2) if sg else comm]


def main():
    with open(PANEL, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    if len(rows) != 150:
        sys.exit(f"{PANEL}: {len(rows)} rows, not 150")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
    out.writerow(COLUMNS)
    for r in rows:
        out.writerow([f"scdblfinder_rerun_{r['object']}", r["log"]] + numbers(f"{PIPELINE}/{r['log']}"))


if __name__ == "__main__":
    main()
