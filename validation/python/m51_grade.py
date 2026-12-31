"""Milestone M51 (docs/PLAN.md Part H5, "Trained model"; decision H-2): the port's trained models against CellBender's
floor (M48). For each sample, the port's training (crates/cellbender/examples/m51_train.rs, its out dir) is measured
from the production run (`prod`) exactly as m48_floor.py measures CellBender's floor runs, on the checks a trained
model gives before the posterior (M52):

  cells_jaccard_distance, n_cells_rel   the cell calls (p > 0.5 over the analysed droplets: the barcodes the
                                        filtered output keeps);
  cell_prob_max_abs, cell_call_flips    the analysed droplets' cell probabilities;
  ambient_tv                            the ambient profile (total variation distance);
  train_elbo_end_rel, test_elbo_end_rel the learning curve's end.

A check passes when the port is no further from prod than the floor (data/cellbender/m48/floor/floor.tsv: the largest
distance over CellBender's other seeds and its CPU run). eberryi's test_elbo_end_rel is excluded, as for the floor.

    PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m51_grade.py <out root> [samples...] > grade.tsv

Reads .h5 files: run through validation/slurm (m51_train.sbatch runs it after training).
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / 'data' / 'cellbender' / 'm48' / 'runs'
FLOOR = ROOT / 'data' / 'cellbender' / 'm48' / 'floor' / 'floor.tsv'
CHECKS = ['cells_jaccard_distance', 'n_cells_rel', 'cell_prob_max_abs', 'cell_call_flips', 'ambient_tv',
          'train_elbo_end_rel', 'test_elbo_end_rel']
EXCLUDED = {('eberryi', 'test_elbo_end_rel')}


def floors():
    out = {}
    with open(FLOOR) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            out[(r['sample'], r['check'])] = float(r['floor'])
    return out


def prod(sample):
    d = RUNS / sample / 'prod'
    with h5py.File(d / ('cellbender_%s.h5' % sample), 'r') as f:
        bcs = f['matrix/barcodes'][()].astype(str)
        dl = f['droplet_latents']
        lat = {'p': dl['cell_probability'][()], 'idx': dl['barcode_indices_for_latents'][()],
               'ambient': f['global_latents/ambient_expression'][()],
               'train': f['metadata/learning_curve_train_elbo'][()], 'test': f['metadata/learning_curve_test_elbo'][()],
               'genes': f['metadata/features_analyzed_inds'][()]}
    cells = [l.strip() for l in open(d / ('cellbender_%s_cell_barcodes.csv' % sample)) if l.strip()]
    return bcs, lat, cells


def ours(out):
    return {'p': np.load(out / 'cell_probability.npy'), 'idx': np.load(out / 'analyzed_barcode_inds.npy'),
            'ambient': np.load(out / 'ambient.npy'), 'train': np.load(out / 'train_elbo.npy'),
            'test': np.load(out / 'test_elbo.npy')}


def distances(bcs, ref, ref_cells, run):
    out = {}
    a = set(ref_cells)
    b = set(bcs[run['idx'][run['p'] > 0.5]])
    out['cells_jaccard_distance'] = 1 - len(a & b) / max(1, len(a | b))
    out['n_cells_rel'] = abs(len(b) - len(a)) / max(1, len(a))
    if np.array_equal(ref['idx'], run['idx']):
        d = np.abs(ref['p'] - run['p'])
        out['cell_prob_max_abs'] = float(d.max()) if d.size else 0.0
        out['cell_call_flips'] = float(np.mean((ref['p'] > 0.5) != (run['p'] > 0.5)))
    else:
        out['cell_prob_max_abs'] = out['cell_call_flips'] = float('nan')
    # CellBender's ambient_expression covers every feature (0 outside the analysed ones); the port's, the analysed
    # genes (the same ones, M49)
    amb = np.zeros_like(ref['ambient'])
    amb[ref['genes']] = run['ambient']
    out['ambient_tv'] = float(0.5 * np.abs(ref['ambient'] - amb).sum())
    out['train_elbo_end_rel'] = float(abs(run['train'][-1] - ref['train'][-1]) / abs(ref['train'][-1]))
    out['test_elbo_end_rel'] = float(abs(run['test'][-1] - ref['test'][-1]) / abs(ref['test'][-1]))
    return out


def main():
    root = Path(sys.argv[1])
    samples = sys.argv[2:] or sorted(p.name for p in root.iterdir() if (p / 'cell_probability.npy').exists())
    fl = floors()
    print('sample\tcheck\tport\tfloor\twithin')
    for s in samples:
        bcs, ref, ref_cells = prod(s)
        dist = distances(bcs, ref, ref_cells, ours(root / s))
        for c in CHECKS:
            f = fl.get((s, c), float('nan'))
            excluded = (s, c) in EXCLUDED
            ok = 'excluded' if excluded else ('yes' if dist[c] <= f else 'no')
            print('%s\t%s\t%.6g\t%.6g\t%s' % (s, c, dist[c], f, ok))


if __name__ == '__main__':
    main()
