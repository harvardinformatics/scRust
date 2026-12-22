"""Milestone M48 (docs/PLAN.md Part H4): run CellBender 0.3.2's `remove-background` with another seed and/or with
dumps of its intermediate state, inside the workflow's own image (Python 3.7; keep this file 3.7-compatible).

    singularity exec ... <image> python -I cellbender_launch.py remove-background <CellBender's own arguments>

The image and CellBender's code are unchanged: this script imports the installed package, wraps a few of its
functions in memory, and calls CellBender's own `main()`. Nothing wrapped draws a random number or changes a value
CellBender computes (the dumps copy tensors to the host with `.detach().cpu()`), so a run with CB_SEED unset (or
1234) gives CellBender's own outputs; M48 checks this against the repeat run of the production command.

Environment:
  CB_SEED   integer seed in place of consts.RANDOM_SEED (1234). Unset: 1234.
  CB_DUMP   directory for the dumps (created). Unset: no dumps.
  CB_DUMP_EPOCHS  comma-separated epochs whose parameters are dumped after the epoch (default 1,2,10,50,100,150).

Dumps (all .npy unless noted; `rng/<tag>.*` are the generators' states at that point, taken without drawing):
  rng/<tag>.numpy_keys.npy (uint32[624]) + rng/<tag>.numpy_meta.json (pos, has_gauss, cached_gaussian);
  rng/<tag>.torch.npy (uint8, the CPU generator); rng/<tag>.cuda.npy (uint8, device 0, when CUDA is used);
  rng/<tag>.python.json (the `random` module's state).
  Tags: after_seed (entry of get_dataset_obj), after_dataset, inference_seed (after run_inference's re-seed,
  before the model's weights), before_loaders, after_loaders, before_training, epoch_NNN_start, epoch_NNN_end,
  posterior_start, posterior_end, mckp_start, mckp_end.
  dataset/: analyzed_barcode_inds, analyzed_gene_inds, empty_barcode_inds (when present), every array or scalar in
    dataset_obj.priors (priors.json for scalars), scalars.json (empty_UMI_threshold and the like).
  loaders/: train_ind_list_initial, test_ind_list_initial, train_empty_ind_list, test_empty_ind_list, meta.json.
  weights/initial/<name>.npy: model.state_dict() and pyro's param store before the first step (names with '.'
    kept, '/' replaced by '__'); weights/epoch_NNN/: the same after epoch NNN (CB_DUMP_EPOCHS).
  epochs/epoch_NNN_ind_list.npy: the training loader's order for epochs 1-3; epochs.tsv: per epoch, the training
    loss as CellBender returns it (repr of the float), the learning rate, the SHA-256 of the order.
  steps.tsv: every svi.step's loss (repr), with its epoch and batch number.
  mckp/call_K/: noise_targets_per_gene, the noise offsets (keys, values), and the estimate (CSR data/indices/indptr
    and shape); meta.json.
"""
import hashlib
import json
import os
import random
import sys

import numpy as np
import torch

import cellbender.base_cli as base_cli
import cellbender.remove_background.consts as consts
import cellbender.remove_background.run as cb_run
import cellbender.remove_background.train as cb_train
import cellbender.remove_background.estimation as cb_est

SEED = os.environ.get('CB_SEED')
DUMP = os.environ.get('CB_DUMP')
DUMP_EPOCHS = set(int(e) for e in os.environ.get('CB_DUMP_EPOCHS', '1,2,10,50,100,150').split(',') if e)

if SEED is not None:
    consts.RANDOM_SEED = int(SEED)


def _p(*parts):
    path = os.path.join(DUMP, *parts)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    return path


def _npy(arr, *parts):
    if isinstance(arr, torch.Tensor):
        arr = arr.detach().cpu().numpy()
    np.save(_p(*parts), np.asarray(arr), allow_pickle=False)


def _json(obj, *parts):
    with open(_p(*parts), 'w') as f:
        json.dump(obj, f, indent=1, sort_keys=True)


def rng(tag):
    """Record every generator's state; reading a state draws nothing."""
    st = np.random.get_state()
    _npy(np.asarray(st[1], dtype=np.uint32), 'rng', tag + '.numpy_keys.npy')
    _json({'kind': st[0], 'pos': int(st[2]), 'has_gauss': int(st[3]), 'cached_gaussian': repr(float(st[4]))},
          'rng', tag + '.numpy_meta.json')
    _npy(torch.get_rng_state(), 'rng', tag + '.torch.npy')
    if torch.cuda.is_available() and torch.cuda.is_initialized():
        _npy(torch.cuda.get_rng_state(0), 'rng', tag + '.cuda.npy')
    pst = random.getstate()
    _json({'version': pst[0], 'state': list(pst[1]), 'gauss_next': repr(pst[2])}, 'rng', tag + '.python.json')


def dump_weights(model, sub):
    import pyro
    for name, t in model.state_dict().items():
        _npy(t, 'weights', sub, 'module__' + name.replace('/', '__') + '.npy')
    store = pyro.get_param_store()
    for name in store.keys():
        _npy(store[name], 'weights', sub, 'param__' + name.replace('/', '__') + '.npy')


def _scalar(v):
    if isinstance(v, torch.Tensor) and v.numel() == 1:
        v = v.item()
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, (bool, int, float, str)) or v is None:
        return repr(v) if isinstance(v, float) else v
    return None


if DUMP is not None:
    os.makedirs(DUMP, exist_ok=True)
    state = {'epoch': 0, 'batch': 0, 'mckp_calls': 0}
    steps = open(_p('steps.tsv'), 'w')
    steps.write('epoch\tbatch\tloss\n')
    epochs_tsv = open(_p('epochs.tsv'), 'w')
    epochs_tsv.write('epoch\ttrain_loss\tlearning_rate\tind_list_sha256\n')

    _get_dataset_obj = cb_run.get_dataset_obj

    def get_dataset_obj(args):
        rng('after_seed')
        d = _get_dataset_obj(args)
        rng('after_dataset')
        for name in ('analyzed_barcode_inds', 'analyzed_gene_inds', 'empty_barcode_inds'):
            if getattr(d, name, None) is not None:
                _npy(getattr(d, name), 'dataset', name + '.npy')
        scal = {}
        for k, v in d.priors.items():
            s = _scalar(v)
            if s is not None or v is None:
                scal[k] = s
            else:
                _npy(v, 'dataset', 'prior__' + k + '.npy')
        _json(scal, 'dataset', 'priors.json')
        other = {}
        for k, v in vars(d).items():
            s = _scalar(v)
            if s is not None:
                other[k] = s
        _json(other, 'dataset', 'scalars.json')
        return d

    cb_run.get_dataset_obj = get_dataset_obj

    _attempt_load_checkpoint = cb_run.attempt_load_checkpoint

    def attempt_load_checkpoint(*a, **k):
        rng('inference_seed')
        return _attempt_load_checkpoint(*a, **k)

    cb_run.attempt_load_checkpoint = attempt_load_checkpoint

    _prep = cb_run.prep_data_for_training

    def prep_data_for_training(*a, **k):
        rng('before_loaders')
        tr, te = _prep(*a, **k)
        rng('after_loaders')
        meta = {}
        for name, ld in (('train', tr), ('test', te)):
            _npy(ld.ind_list.copy(), 'loaders', name + '_ind_list_initial.npy')
            _npy(ld.empty_ind_list.copy(), 'loaders', name + '_empty_ind_list.npy')
            meta[name] = {'cell_batch_size': int(ld.cell_batch_size), 'fraction_empties': repr(ld.fraction_empties)}
        _json(meta, 'loaders', 'meta.json')
        return tr, te

    cb_run.prep_data_for_training = prep_data_for_training

    _SVI = cb_run.SVI

    class SVI(_SVI):
        def step(self, *a, **k):
            loss = _SVI.step(self, *a, **k)
            state['batch'] += 1
            steps.write('%d\t%d\t%r\n' % (state['epoch'], state['batch'], float(loss)))
            return loss

    cb_run.SVI = SVI

    _run_training = cb_run.run_training

    def run_training(model, args, svi, train_loader, test_loader, *a, **k):
        rng('before_training')
        dump_weights(model, 'initial')
        _train_epoch = cb_train.train_epoch

        def train_epoch(svi_, loader):
            state['epoch'] += 1
            state['batch'] = 0
            e = state['epoch']
            rng('epoch_%03d_start' % e)
            order = loader.ind_list.copy()
            if e <= 3:
                _npy(order, 'epochs', 'epoch_%03d_ind_list.npy' % e)
            loss = _train_epoch(svi_, loader)
            rng('epoch_%03d_end' % e)
            try:
                lr = list(svi_.optim.optim_objs.values())[0].get_last_lr()[0]
            except Exception:
                lr = float('nan')
            epochs_tsv.write('%d\t%r\t%r\t%s\n' % (e, float(loss), float(lr),
                                                   hashlib.sha256(np.ascontiguousarray(order).tobytes()).hexdigest()))
            epochs_tsv.flush()
            steps.flush()
            if e in DUMP_EPOCHS:
                dump_weights(model, 'epoch_%03d' % e)
            return loss

        cb_train.train_epoch = train_epoch
        try:
            return _run_training(model, args, svi, train_loader, test_loader, *a, **k)
        finally:
            cb_train.train_epoch = _train_epoch

    cb_run.run_training = run_training

    _post = cb_run.load_or_compute_posterior_and_save

    def load_or_compute_posterior_and_save(*a, **k):
        rng('posterior_start')
        p = _post(*a, **k)
        rng('posterior_end')
        return p

    cb_run.load_or_compute_posterior_and_save = load_or_compute_posterior_and_save

    _mckp = cb_est.MultipleChoiceKnapsack.estimate_noise

    def estimate_noise(self, noise_log_prob_coo, noise_offsets, noise_targets_per_gene, *a, **k):
        state['mckp_calls'] += 1
        sub = 'call_%d' % state['mckp_calls']
        rng('mckp_start')
        _npy(np.asarray(noise_targets_per_gene), 'mckp', sub, 'noise_targets_per_gene.npy')
        keys = np.fromiter(noise_offsets.keys(), dtype=np.int64, count=len(noise_offsets))
        _npy(keys, 'mckp', sub, 'noise_offsets_keys.npy')
        _npy(np.array([noise_offsets[i] for i in keys.tolist()], dtype=np.int64), 'mckp', sub,
             'noise_offsets_values.npy')
        out = _mckp(self, noise_log_prob_coo, noise_offsets, noise_targets_per_gene, *a, **k)
        rng('mckp_end')
        csr = out.tocsr()
        for name in ('data', 'indices', 'indptr'):
            _npy(getattr(csr, name), 'mckp', sub, 'estimate_' + name + '.npy')
        _json({'shape': list(csr.shape), 'args': [repr(x) for x in a],
               'kwargs': {kk: repr(v) for kk, v in k.items()}}, 'mckp', sub, 'meta.json')
        return out

    cb_est.MultipleChoiceKnapsack.estimate_noise = estimate_noise

if __name__ == '__main__':
    sys.argv[0] = 'cellbender'
    rc = base_cli.main()
    if DUMP is not None:
        steps.close()
        epochs_tsv.close()
    sys.exit(rc)
