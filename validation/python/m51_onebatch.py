"""Milestone M51 (docs/PLAN.md Part H5, "Model pieces"; the user's approval of 2026-12-28): one batch's forward and
backward pass of CellBender 0.3.2's model, from the parameters the instrumented runs dumped (M48), on the CPU, inside
the workflow's own image (Python 3.7; keep this file 3.7-compatible).

    singularity exec ... <image> python -I m51_onebatch.py <out dir> <ckpt.tar.gz> <weights dir> \
        remove-background --input <raw h5> --output <tmp>/x.h5 --learning-rate <lr> --cpu-threads 1

CellBender's own `main()` runs as it does in production, without `--cuda`: the dataset, the priors, the trimming, the
model, the loaders (numpy's stream as in M49) and the optimiser are CellBender's own. Only `run_training` is replaced:
instead of training, it takes the first training batch (epoch 1's first batch, as in production) and, at each point
(the initial weights; the dumped parameters after epochs 10 and 150), evaluates TraceEnum_ELBO's surrogate loss and its
gradients three times:

  f32 record   CellBender's float32 code as it is; every random draw is recorded on the way (pass-through wrappers
               of torch's standard normal, standard gamma and Dirichlet samplers and of dropout1d's mask);
  f32 replay   the same with the recorded draws replayed (must equal the record run bit for bit: checks the replay);
  f64 replay   the whole model in float64 with the same draws, as the rounding floor.

At the initial point the record run also takes one optimiser step (ClippedAdam inside OneCycleLR, CellBender's own
scheduler, its first step) and dumps the parameters after it, with the decoder's BatchNorm running statistics.

The encoder's frozen offset (the logit and epsilon offsets set from the first minibatch) is not in the dumps; for
epochs 10 and 150 it is read from the instrumented run's final checkpoint (the pickled model in ckpt.tar.gz). At the
initial point it is set, as in production, from this batch.

Output, <out dir>/:
  batch.npz            the batch (dense float32 as CSR: data, indices, indptr, shape) and meta.json (sizes, offsets);
  <point>/draws/       normal_<k>.npy, gamma_<k>.npy, dirichlet_<k>.npy, dropout_<k>.npy, in call order;
  <point>/<mode>/      loss.json (the loss, the per-site log-probability sums of both traces, the encoder's outputs'
                       sums), grads/<param>.npy (the gradient of every unconstrained parameter, float32),
                       params/<param>.npy (the unconstrained values used; small parameters only),
                       values/<site>.npy (the guide's sampled values; record mode);
  initial/step/        after the first optimiser step: params/<param>.npy (every parameter, unconstrained, float32),
                       decoder_buffers/<name>.npy, lr.json.
"""
import json
import os
import sys
import tarfile
import tempfile

import numpy as np
import torch

import pyro
import pyro.poutine as poutine
from pyro.infer.traceenum_elbo import _compute_dice_elbo
from torch.distributions import constraints, transform_to

import cellbender.base_cli as base_cli
import cellbender.remove_background.run as cb_run
import torch.distributions.gamma as td_gamma
import torch.distributions.normal as td_normal
import torch.nn.functional as F

OUT, CKPT, WEIGHTS = sys.argv[1], sys.argv[2], sys.argv[3]
sys.argv = [sys.argv[0]] + sys.argv[4:]

POINTS = [('initial', 'initial'), ('epoch_010', 'epoch_010'), ('epoch_150', 'epoch_150')]
SMALL = 100000  # parameters up to this size also have their values dumped


def _save(arr, *parts):
    path = os.path.join(OUT, *parts)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.save(path, arr)


def _json(obj, *parts):
    path = os.path.join(OUT, *parts)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1, sort_keys=True)


# ---- the draws: record or replay -------------------------------------------------------------------------------
class Draws:
    mode = 'off'   # 'record' | 'replay'
    rec = None      # dict kind -> list of float32 numpy arrays
    pos = None


_orig_normal = td_normal._standard_normal
_orig_gamma = td_gamma._standard_gamma
_orig_dirichlet = torch._sample_dirichlet
_orig_dropout1d = F.dropout1d


def _take(kind, like_dtype):
    k = Draws.pos[kind]
    Draws.pos[kind] = k + 1
    return torch.from_numpy(Draws.rec[kind][k]).to(like_dtype)


def standard_normal(shape, dtype, device):
    if Draws.mode == 'replay':
        x = _take('normal', dtype)
        assert tuple(x.shape) == tuple(shape), (x.shape, shape)
        return x
    x = _orig_normal(shape, dtype=dtype, device=device)
    if Draws.mode == 'record':
        Draws.rec['normal'].append(x.detach().cpu().numpy().copy())
    return x


class _ReplayGamma(torch.autograd.Function):
    @staticmethod
    def forward(ctx, concentration):
        x = _take('gamma', concentration.dtype)
        assert x.shape == concentration.shape
        ctx.save_for_backward(x, concentration)
        return x

    @staticmethod
    def backward(ctx, grad):
        x, concentration = ctx.saved_tensors
        return grad * torch._standard_gamma_grad(concentration, x)


def standard_gamma(concentration):
    if Draws.mode == 'replay':
        return _ReplayGamma.apply(concentration)
    x = _orig_gamma(concentration)
    if Draws.mode == 'record':
        Draws.rec['gamma'].append(x.detach().cpu().numpy().copy())
    return x


def sample_dirichlet(concentration):
    if Draws.mode == 'replay':
        x = _take('dirichlet', concentration.dtype)
        assert x.shape == concentration.shape
        return x
    x = _orig_dirichlet(concentration)
    if Draws.mode == 'record':
        Draws.rec['dirichlet'].append(x.detach().cpu().numpy().copy())
    return x


def dropout1d(input, p=0.5, training=True, inplace=False):
    assert input.dim() == 2 and not inplace and p == 0.5 and training
    if Draws.mode == 'replay':
        keep = _take('dropout', input.dtype)
        return input * (keep * 2.).unsqueeze(-1)
    out = _orig_dropout1d(input, p, training, inplace)
    if Draws.mode == 'record':
        keep = (out != 0).any(dim=-1).to(torch.float32)
        Draws.rec['dropout'].append(keep.detach().cpu().numpy().copy())
    return out


td_normal._standard_normal = standard_normal
td_gamma._standard_gamma = standard_gamma
torch._sample_dirichlet = sample_dirichlet
F.dropout1d = dropout1d


# ---- the parameters -----------------------------------------------------------------------------------------------
CONSTRAINTS = {
    'chi_ambient': constraints.simplex,
    'd_cell_scale': constraints.positive,
    'd_empty_loc': constraints.positive,
    'd_empty_scale': constraints.positive,
    'phi_loc': constraints.positive,
    'phi_scale': constraints.positive,
    'rho_alpha': constraints.interval(0.001, 1000.),
    'rho_beta': constraints.interval(0.001, 1000.),
}


INITIAL_MODULES = {}  # the modules' freshly built state (CellBender's initial weights), before any call


def modules(model):
    return [('decoder', model.decoder)] + [('encoder_' + k, v) for k, v in model.encoder.items()]


def load_point(model, sub, dtype):
    """The param store and the decoder's buffers from weights/<sub>/ (M48's dump: constrained values). At the initial
    point the store is empty (CellBender registers its parameters at the first step) and the modules get back their
    freshly built state."""
    store = pyro.get_param_store()
    store.clear()
    if sub == 'initial':
        for name, mod in modules(model):
            sd = {k: (v.to(dtype) if v.is_floating_point() else v) for k, v in INITIAL_MODULES[name].items()}
            mod.load_state_dict(sd)
        return []
    d = os.path.join(WEIGHTS, sub)
    names = sorted(f[len('param__'):-4] for f in os.listdir(d) if f.startswith('param__'))
    for fname in names:
        name = fname.replace('__', '/')
        value = torch.from_numpy(np.load(os.path.join(d, 'param__' + fname + '.npy'))).to(dtype)
        store.setdefault(name, value, CONSTRAINTS.get(name, constraints.real))
    sd = model.decoder.state_dict()
    for key in list(sd.keys()):
        arr = np.load(os.path.join(d, 'module__decoder.' + key + '.npy'))
        t = torch.from_numpy(arr)
        sd[key] = t if t.dtype in (torch.int64,) else t.to(dtype)
    model.decoder.load_state_dict(sd)
    return names


ORIGINAL = {}  # the model's own tensors, with CellBender's dtypes (d_cell_scale_prior is float64 in production)


def model_to(model, dtype):
    if not ORIGINAL:
        ORIGINAL.update((k, v) for k, v in vars(model).items() if isinstance(v, torch.Tensor))
    for key, val in ORIGINAL.items():
        setattr(model, key, val.to(dtype) if (dtype == torch.float64 and val.is_floating_point()) else val)
    model.decoder.to(dtype)
    for enc in model.encoder.values():
        enc.to(dtype)


def evaluate(model, svi, x, point, mode, offset):
    """One surrogate loss and its gradients; returns (loss, grads dict, traces summary)."""
    enc_other = model.encoder['other']
    enc_other.offset = None if offset is None else dict(offset)
    model.train()
    elbo = svi.loss_and_grads.__self__  # the TraceEnum_ELBO object run_inference built
    with poutine.trace(param_only=True) as param_capture:
        traces = list(elbo._get_traces(model.model, model.guide, (x,), {}))
        assert len(traces) == 1
        model_trace, guide_trace = traces[0]
        surrogate = _compute_dice_elbo(model_trace, guide_trace)
        loss = -surrogate
        loss.backward()
    params = set(site['value'].unconstrained() for site in param_capture.trace.nodes.values())
    store = pyro.get_param_store()
    grads = {}
    for name in store.keys():
        u = store._params[name]
        grads[name] = None if u.grad is None else u.grad.detach().cpu().numpy().astype(np.float32)
    sites = {}
    for tag, tr in (('model', model_trace), ('guide', guide_trace)):
        for name, site in tr.nodes.items():
            if site['type'] != 'sample':
                continue
            lp = site['packed'].get('log_prob')
            entry = {'shape': list(site['value'].shape)}
            if isinstance(lp, torch.Tensor):
                entry['log_prob_sum'] = float(lp.detach().double().sum())
                entry['log_prob_shape'] = list(lp.shape)
            sites[tag + ':' + name] = entry
            if mode == 'record' and tag == 'guide':
                _save(site['value'].detach().cpu().numpy(), point, 'f32_record', 'values', name + '.npy')
    out_offset = dict(enc_other.offset)
    return float(loss.item()), grads, sites, params, out_offset


def run_training(model, args, svi, train_loader, test_loader, *a, **k):
    for name, mod in modules(model):
        INITIAL_MODULES[name] = {k: v.detach().clone() for k, v in mod.state_dict().items()}
    x = next(train_loader)  # epoch 1's first batch, after len(train_loader)'s pass, as in production
    xn = x.detach().cpu().numpy()
    rows, cols = np.nonzero(xn)
    indptr = np.zeros(xn.shape[0] + 1, dtype=np.int64)
    np.add.at(indptr, rows + 1, 1)
    np.savez(os.path.join(OUT, 'batch.npz'), data=xn[rows, cols], indices=cols.astype(np.int64),
             indptr=np.cumsum(indptr), shape=np.array(xn.shape))
    meta = {'batch_shape': list(xn.shape), 'cell_batch_size': train_loader.cell_batch_size,
            'n_batches': len(train_loader), 'torch_threads': torch.get_num_threads(),
            'torch': torch.__version__, 'pyro': pyro.__version__}

    # The encoder's offset as the run froze it, from the instrumented run's final checkpoint.
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(CKPT) as tar:
            member = [m for m in tar.getmembers() if m.name.endswith('_model.torch')][0]
            tar.extract(member, tmp)
        ckpt_model = torch.load(os.path.join(tmp, member.name), map_location='cpu')
        run_offset = dict(ckpt_model.encoder['other'].offset)
    meta['checkpoint_offset'] = run_offset

    for point, sub in POINTS:
        offset = None if point == 'initial' else run_offset
        summary = {}
        results = {}
        for mode, dtype in (('record', torch.float32), ('replay', torch.float32), ('replay', torch.float64)):
            tag = ('f32_' if dtype == torch.float32 else 'f64_') + mode
            torch.set_default_dtype(dtype)
            model_to(model, dtype)
            names = load_point(model, sub, dtype)
            xx = x.to(dtype)
            if mode == 'record':
                Draws.rec = {'normal': [], 'gamma': [], 'dirichlet': [], 'dropout': []}
            Draws.pos = {'normal': 0, 'gamma': 0, 'dirichlet': 0, 'dropout': 0}
            Draws.mode = mode
            loss, grads, sites, params, used_offset = evaluate(model, svi, xx, point, mode, offset)
            Draws.mode = 'off'
            if mode == 'replay':
                assert all(Draws.pos[kd] == len(Draws.rec[kd]) for kd in Draws.pos), Draws.pos
            results[tag] = (loss, grads)
            if tag != 'f32_replay':
                for name, g in grads.items():
                    if g is not None:
                        _save(g, point, tag, 'grads', name.replace('/', '__') + '.npy')
                store = pyro.get_param_store()
                for name in store.keys():
                    u = store._params[name].detach().cpu().numpy()
                    if u.size <= SMALL:
                        _save(u, point, tag, 'params', name.replace('/', '__') + '.npy')
                _json({'loss': loss, 'loss_repr': repr(loss), 'sites': sites, 'offset': used_offset,
                       'params_loaded': names}, point, tag, 'loss.json')
            if tag == 'f32_record':
                for kind, lst in Draws.rec.items():
                    for i, arr in enumerate(lst):
                        _save(arr, point, 'draws', '%s_%d.npy' % (kind, i))
                if point == 'initial':
                    # CellBender's first optimiser step (SVI.step: optim(params), zero_grads; then the scheduler).
                    svi.optim(params)
                    pyro.infer.util.zero_grads(params)
                    lr = list(svi.optim.optim_objs.values())[0].get_last_lr()[0]
                    store = pyro.get_param_store()
                    for name in store.keys():
                        _save(store._params[name].detach().cpu().numpy().astype(np.float32),
                              point, 'step', 'params', name.replace('/', '__') + '.npy')
                    for key, val in model.decoder.state_dict().items():
                        _save(val.detach().cpu().numpy(), point, 'step', 'decoder_buffers', key + '.npy')
                    _json({'lr_used': lr}, point, 'step', 'lr.json')
            # zero the gradients for the next evaluation
            for name in pyro.get_param_store().keys():
                pyro.get_param_store()._params[name].grad = None
        # the replay must equal the record run bit for bit
        l0, g0 = results['f32_record']
        l1, g1 = results['f32_replay']
        same = (l0 == l1) and all((g0[n] is None and g1[n] is None) or np.array_equal(g0[n], g1[n]) for n in g0)
        summary['replay_equals_record'] = bool(same)
        summary['loss'] = {t: results[t][0] for t in results}
        _json(summary, point, 'summary.json')
        torch.set_default_dtype(torch.float32)
        model_to(model, torch.float32)
    _json(meta, 'meta.json')
    print('m51_onebatch: done', flush=True)
    sys.exit(0)


cb_run.run_training = run_training

if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    sys.exit(base_cli.main())
