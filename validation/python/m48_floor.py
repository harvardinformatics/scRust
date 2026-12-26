"""Milestone M48 (docs/PLAN.md Part H4, H5; decision H-2): the floor. For each sample of tier T and tier P, every
M48 run against the repeat of the production command (`prod`), and the workflow's kept run against it too:

  - identity: the metrics CSV and the cell barcodes CSV byte for byte, and every dataset of the two output .h5
    files and the posterior .h5 value for value (`h5_identical`: 1 when all are);
  - the graded checks of H5, as distances from `prod` (0 when identical):
      cells_jaccard_distance   1 - Jaccard of the cell barcodes;
      n_cells_rel              |found cells - prod's| / prod's;
      cell_prob_max_abs        max |cell_probability - prod's| over the analysed droplets;
      cell_call_flips          droplets whose call (p > 0.5) differs, as a fraction of the analysed;
      ambient_tv               total variation distance of ambient_expression (half the L1 distance);
      train_elbo_end_rel       |last train ELBO - prod's| / |prod's|;
      test_elbo_end_rel        the same for the last test ELBO;
      removed_total_rel        |total counts removed - prod's| / prod's (the metrics);
      removed_gene_l1          sum over genes of |counts removed - prod's| / prod's total removed;
      removed_cell_l1          the same over the cells both runs call, per cell;
      removed_cell_max_abs     max over those cells of |counts removed - prod's|.
    "Counts removed" are the raw counts minus the output .h5's (`cellbender_<s>.h5`, all barcodes).

The floor of a check is its largest value over the floor runs: the five other seeds (`seed1`-`seed5`), and
CellBender's CPU path (`cpu`, seed 1234) where it was run (not on ghirsutum2 and eberryi; H-5). That is how far
CellBender's own runs land from the production run when only the seed or the kernel changes. The CPU run is
counted by the user's decision of 2026-12-25 ("Count CPU run in floor"): it fell outside the five seeds' floor on
three of seven samples. The instrumented run (`inst`) and the kept production run (`kept`) are reported beside it.

Writes data/cellbender/m48/floor/floor_long.tsv (sample, variant, check, value) and floor.tsv (one row per sample
and check: the floor, each seed, cpu, inst, kept). Reads h5 files: run through validation/slurm/m48_floor.sbatch.

    PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m48_floor.py
"""
import csv
import hashlib
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / 'data' / 'cellbender' / 'm48' / 'runs'
OUT = ROOT / 'data' / 'cellbender' / 'm48' / 'floor'
PANEL = ROOT / 'validation' / 'cellbender_panel.tsv'
SAMPLES = ['test', 'nvectensis', 'sc109', 'SRR18256555', 'chickenamygdala', 'obOLsample1', 'ghirsutum2', 'eberryi',
           'sscovelli']
VARIANTS = ['inst', 'seed1', 'seed2', 'seed3', 'seed4', 'seed5', 'cpu', 'kept']
FLOOR_RUNS = ['seed1', 'seed2', 'seed3', 'seed4', 'seed5', 'cpu']
CHECKS = ['h5_identical', 'cells_jaccard_distance', 'n_cells_rel', 'cell_prob_max_abs', 'cell_call_flips',
          'ambient_tv', 'train_elbo_end_rel', 'test_elbo_end_rel', 'removed_total_rel', 'removed_gene_l1',
          'removed_cell_l1', 'removed_cell_max_abs']


def kept_dirs():
    out = {}
    with open(PANEL) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            out[r['sample']] = Path(r['kept_dir'])
    return out


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run_files(d, s):
    return {'base': d / ('cellbender_%s.h5' % s), 'filtered': d / ('cellbender_%s_filtered.h5' % s),
            'posterior': d / ('cellbender_%s_posterior.h5' % s), 'metrics': d / ('cellbender_%s_metrics.csv' % s),
            'barcodes': d / ('cellbender_%s_cell_barcodes.csv' % s)}


def complete(d, s):
    f = run_files(d, s)
    return all(f[k].exists() and f[k].stat().st_size > 1000 for k in ('base', 'filtered', 'posterior')) \
        and f['metrics'].exists() and f['barcodes'].exists()


def h5_items(path):
    items = {}

    def visit(name, obj):
        if isinstance(obj, h5py.Dataset):
            items[name] = obj[()]
    with h5py.File(path, 'r') as f:
        f.visititems(visit)
    return items


def same_value(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape or a.dtype != b.dtype:
        return False
    if a.dtype.kind == 'O':
        return bool(np.array_equal(a, b))
    return a.tobytes() == b.tobytes()


def h5_identical(a, b):
    for k in ('base', 'filtered', 'posterior'):
        x, y = h5_items(a[k]), h5_items(b[k])
        if set(x) != set(y) or not all(same_value(x[n], y[n]) for n in x):
            return False
    return sha(a['metrics']) == sha(b['metrics']) and sha(a['barcodes']) == sha(b['barcodes'])


def metrics(p):
    with open(p) as f:
        return {r[0]: float(r[1]) for r in csv.reader(f) if len(r) == 2}


def totals(data, indices, indptr, shape):
    """Per-barcode (column) and per-gene (row) sums of a CSC matrix, exact in int64."""
    cols = np.repeat(np.arange(shape[1]), np.diff(indptr))
    per_bc = np.zeros(shape[1], np.int64)
    np.add.at(per_bc, cols, data)
    per_gene = np.zeros(shape[0], np.int64)
    np.add.at(per_gene, indices, data)
    return per_bc, per_gene


def load(files):
    with h5py.File(files['base'], 'r') as f:
        m = f['matrix']
        shape = tuple(m['shape'][()])
        data = m['data'][()].astype(np.int64)
        indptr = m['indptr'][()].astype(np.int64)
        indices = m['indices'][()].astype(np.int64)
        bcs = m['barcodes'][()]
        per_bc, per_gene = totals(data, indices, indptr, shape)
        dl = f['droplet_latents']
        lat = {'p': dl['cell_probability'][()], 'idx': dl['barcode_indices_for_latents'][()],
               'ambient': f['global_latents/ambient_expression'][()],
               'train': f['metadata/learning_curve_train_elbo'][()], 'test': f['metadata/learning_curve_test_elbo'][()]}
    cells = [l.strip() for l in open(files['barcodes']) if l.strip()]
    return {'shape': shape, 'per_bc': per_bc, 'per_gene': per_gene, 'bcs': bcs, 'lat': lat, 'cells': cells,
            'metrics': metrics(files['metrics'])}


def raw_counts(sample, bcs_ref):
    """Raw per-barcode and per-gene totals, from the input .h5 read by the reference run (same order)."""
    import subprocess
    inputs = subprocess.run(['bash', '-c', 'source %s; for i in "${!SAMPLES[@]}"; do echo "${SAMPLES[$i]} ${INPUTS[$i]}"; done'
                             % (ROOT / 'validation' / 'slurm' / 'm48_samples.sh')], capture_output=True, text=True,
                            check=True).stdout.split('\n')
    path = dict(l.split(' ', 1) for l in inputs if l)[sample]
    with h5py.File(path, 'r') as f:
        m = f['matrix']
        data = m['data'][()].astype(np.int64)
        indptr = m['indptr'][()].astype(np.int64)
        indices = m['indices'][()].astype(np.int64)
        shape = tuple(m['shape'][()])
        bcs = m['barcodes'][()]
    if not np.array_equal(bcs, bcs_ref):
        sys.exit('%s: the output .h5 barcodes are not the input\'s' % sample)
    return totals(data, indices, indptr, shape)


def distances(ref, run, raw):
    out = {}
    a, b = set(ref['cells']), set(run['cells'])
    out['cells_jaccard_distance'] = 1 - len(a & b) / max(1, len(a | b))
    out['n_cells_rel'] = abs(len(b) - len(a)) / max(1, len(a))
    if np.array_equal(ref['lat']['idx'], run['lat']['idx']):
        d = np.abs(ref['lat']['p'] - run['lat']['p'])
        out['cell_prob_max_abs'] = float(d.max()) if d.size else 0.0
        out['cell_call_flips'] = float(np.mean((ref['lat']['p'] > 0.5) != (run['lat']['p'] > 0.5)))
    else:
        out['cell_prob_max_abs'] = out['cell_call_flips'] = float('nan')
    out['ambient_tv'] = float(0.5 * np.abs(ref['lat']['ambient'] - run['lat']['ambient']).sum())
    out['train_elbo_end_rel'] = float(abs(run['lat']['train'][-1] - ref['lat']['train'][-1]) / abs(ref['lat']['train'][-1]))
    out['test_elbo_end_rel'] = float(abs(run['lat']['test'][-1] - ref['lat']['test'][-1]) / abs(ref['lat']['test'][-1]))
    rm_ref = ref['metrics']['total_counts_removed']
    out['removed_total_rel'] = abs(run['metrics']['total_counts_removed'] - rm_ref) / max(1.0, rm_ref)
    raw_bc, raw_gene = raw
    g_ref, g_run = raw_gene - ref['per_gene'], raw_gene - run['per_gene']
    out['removed_gene_l1'] = float(np.abs(g_run - g_ref).sum() / max(1.0, g_ref.sum()))
    bc_index = {bc: i for i, bc in enumerate(ref['bcs'].astype(str))}
    both = [bc_index[c] for c in sorted(a & b)]
    c_ref, c_run = (raw_bc - ref['per_bc'])[both], (raw_bc - run['per_bc'])[both]
    out['removed_cell_l1'] = float(np.abs(c_run - c_ref).sum() / max(1.0, c_ref.sum()))
    out['removed_cell_max_abs'] = float(np.abs(c_run - c_ref).max()) if both else 0.0
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    kept = kept_dirs()
    rows = []
    for s in SAMPLES:
        ref_dir = RUNS / s / 'prod'
        if not complete(ref_dir, s):
            print('%s: prod incomplete, skipped' % s)
            continue
        ref_files = run_files(ref_dir, s)
        ref = load(ref_files)
        raw = raw_counts(s, ref['bcs'])
        for v in VARIANTS:
            d = kept.get(s) if v == 'kept' else RUNS / s / v
            if d is None or not complete(d, s):
                print('%s %s: absent or incomplete' % (s, v))
                continue
            files = run_files(d, s)
            row = {'h5_identical': int(h5_identical(ref_files, files))}
            row.update(distances(ref, load(files), raw))
            for c in CHECKS:
                rows.append((s, v, c, row[c]))
            print('%s %s: identical=%d jaccard_dist=%.4g removed_cell_l1=%.4g' % (s, v, row['h5_identical'],
                  row['cells_jaccard_distance'], row['removed_cell_l1']), flush=True)
    with open(OUT / 'floor_long.tsv', 'w') as f:
        f.write('sample\tvariant\tcheck\tvalue\n')
        for r in rows:
            f.write('%s\t%s\t%s\t%r\n' % r)
    table = {}
    for s, v, c, x in rows:
        table.setdefault((s, c), {})[v] = x
    with open(OUT / 'floor.tsv', 'w') as f:
        f.write('\t'.join(['sample', 'check', 'floor'] + VARIANTS) + '\n')
        for (s, c), d in table.items():
            seeds = [d[k] for k in FLOOR_RUNS if k in d]
            fl = max(seeds) if seeds and c != 'h5_identical' else (min(seeds) if seeds else float('nan'))
            f.write('\t'.join([s, c, '%.6g' % fl] + ['%.6g' % d[v] if v in d else 'NA' for v in VARIANTS]) + '\n')
    print('wrote', OUT / 'floor.tsv')


if __name__ == '__main__':
    main()
