"""Milestone M48 (docs/PLAN.md Part H4): write validation/cellbender_panel.tsv, the 30 samples of the workflow's
CellBender arm and what its own runs record about each, from the workflow's files (read only):
  results/cellbender/cellbender_<sample>_adaptive_status.txt   the adaptive step's outcome and the run kept;
  scratch/cellbender/<sample>/<kept run>/cellbender_<sample>.log   the kept run's log.

Columns: sample, input (the raw .h5), outcome, kept_run, learning_rate (the kept run's), features (in the file),
features_nonzero, features_analysed, prior_cell_counts, prior_empty_counts, count_threshold (barcodes below it are
excluded), probable_cells, additional_barcodes, empty_droplets, largest_surely_empty, s_per_epoch (the log's
"seconds per epoch", epoch 2), epochs, checkpoint_loaded, start, training_end, end (the log's times), wall_min,
mckp_s, kept_dir.

Slurm's accounting no longer holds the production jobs (sacct over 2026-08 to 2026-11 returns none), so the nodes,
GPUs and peak RSS the plan lists are not available; the logs' times stand in for the wall time.

    PYTHONNOUSERSITE=1 .envs/loaders-py/bin/python -I validation/python/m48_panel.py
"""
import re
import sys
from datetime import datetime
from pathlib import Path

PIPE = Path('/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing')
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'validation' / 'cellbender_panel.tsv'

PATTERNS = {
    'input': r'--input (\S+)',
    'learning_rate_log': r'--learning-rate (\S+)',
    'features': r'Features in dataset: (\d+) Gene Expression',
    'features_nonzero': r'(\d+) features have nonzero counts',
    'prior_cell_counts': r'Prior on counts for cells is (\d+)',
    'prior_empty_counts': r'Prior on counts for empty droplets is (\d+)',
    'features_analysed': r'Including (\d+) features in the analysis',
    'count_threshold': r'Excluding barcodes with counts below (\d+)',
    'probable_cells': r'Using (\d+) probable cell barcodes',
    'additional_barcodes': r'plus an additional (\d+) barcodes',
    'empty_droplets': r'and (\d+) empty droplets',
    'largest_surely_empty': r'Largest surely-empty droplet has (\d+) UMI counts',
    's_per_epoch': r'\(([\d.]+) seconds per epoch\)',
    'mckp_s': r'Total MCKP estimation time = ([\d.]+) sec',
}
STAMP = re.compile(r'^cellbender:remove-background: (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)$')
COLS = ['sample', 'input', 'outcome', 'kept_run', 'learning_rate', 'features', 'features_nonzero',
        'features_analysed', 'prior_cell_counts', 'prior_empty_counts', 'count_threshold', 'probable_cells',
        'additional_barcodes', 'empty_droplets', 'largest_surely_empty', 's_per_epoch', 'epochs',
        'checkpoint_loaded', 'start', 'training_end', 'end', 'wall_min', 'mckp_s', 'kept_dir']


def parse_status(path):
    d = {}
    for line in path.read_text().splitlines():
        k, _, v = line.partition('\t')
        d[k] = v
    return d


def parse_log(path):
    text = path.read_text(errors='replace')
    row = {}
    for k, pat in PATTERNS.items():
        m = re.search(pat, text)
        row[k] = m.group(1) if m else 'NA'
    row['epochs'] = str(len(set(re.findall(r'\[epoch (\d+)\]', text))))
    row['checkpoint_loaded'] = 'yes' if 'Checkpoint loaded successfully' in text else 'no'
    stamps = [m.group(1) for m in map(STAMP.match, text.splitlines()) if m]
    lines = text.splitlines()
    t_end = 'NA'
    for i, line in enumerate(lines):
        if 'Inference procedure complete' in line:
            for back in range(i - 1, -1, -1):
                m = STAMP.match(lines[back])
                if m:
                    t_end = m.group(1)
                    break
            break
    row['start'] = stamps[0] if stamps else 'NA'
    row['training_end'] = t_end
    row['end'] = stamps[-1] if stamps else 'NA'
    if stamps:
        fmt = '%Y-%m-%d %H:%M:%S'
        row['wall_min'] = '%.1f' % ((datetime.strptime(stamps[-1], fmt) -
                                     datetime.strptime(stamps[0], fmt)).total_seconds() / 60)
    else:
        row['wall_min'] = 'NA'
    return row


def main():
    rows = []
    for st in sorted((PIPE / 'results' / 'cellbender').glob('cellbender_*_adaptive_status.txt')):
        status = parse_status(st)
        sample = status['sample']
        kept = status['kept_run']
        lr = status['rerun_learning_rate'] if kept == 'rerun' else status['initial_learning_rate']
        kept_dir = PIPE / 'scratch' / 'cellbender' / sample / kept
        row = {'sample': sample, 'outcome': status['outcome'], 'kept_run': kept, 'learning_rate': lr,
               'kept_dir': str(kept_dir)}
        row.update(parse_log(kept_dir / ('cellbender_%s.log' % sample)))
        if row['learning_rate_log'] != lr:
            sys.exit('%s: the status says lr %s, the log %s' % (sample, lr, row['learning_rate_log']))
        rows.append(row)
    if len(rows) != 30:
        sys.exit('expected 30 samples, found %d' % len(rows))
    with open(OUT, 'w') as f:
        f.write('\t'.join(COLS) + '\n')
        for r in rows:
            f.write('\t'.join(r[c] for c in COLS) + '\n')
    print('wrote %s (%d samples)' % (OUT, len(rows)))


if __name__ == '__main__':
    main()
