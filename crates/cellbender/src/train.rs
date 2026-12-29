//! CellBender's training (`train.py: run_training`, `train_epoch`, `evaluate_epoch`; docs/PLAN.md H1
//! step 5) and the encoder's latents after it (`posterior._get_latents_map`, for the cell
//! probabilities).
//!
//! - numpy's stream drives the loaders exactly as in CellBender (M49: the split, the shuffles,
//!   `len(train_loader)`'s pass, one choice of empties per batch, `len(test_loader)` at epoch 1, a test
//!   pass every 5th epoch);
//! - each step: the surrogate loss and its gradients ([`model::evaluate_mode`]), ClippedAdam with the
//!   schedule's rate and beta1, the scheduler's step, the decoder's running statistics;
//! - each epoch's training loss is CellBender's: the sum of the steps' losses over the batches' sizes;
//! - every 5th epoch, the test loss with the decoder in eval mode (`model.eval()`) and no gradients;
//! - the guide's draws come from [`draws`] (H3), seeded by `seed`.

use std::time::Instant;

use crate::dataset::Dataset;
use crate::draws::{self, Stream};
use crate::loaders::{Batch, Loaders};
use crate::model::{self, Consts, Mode, State};
use crate::optim::{adam_step, AdamState, OneCycle};
use crate::rng::NumpyRandom;

/// `--learning-rate`, `--epochs`, the draws' seed; CellBender's defaults otherwise.
#[derive(Clone, Debug)]
pub struct Options {
    pub learning_rate: f64,
    pub epochs: usize,
    pub seed: u64,
    pub fraction_empties: f64,
    /// Test every `test_freq` epochs (`run_training(test_freq=5)`).
    pub test_freq: usize,
}

impl Default for Options {
    fn default() -> Options {
        Options { learning_rate: 1e-4, epochs: 150, seed: 1234, fraction_empties: 0.2, test_freq: 5 }
    }
}

/// The analysed droplets' and the empty pool's counts over the analysed genes, as float32 rows
/// (`get_count_matrix`, `get_count_matrix_empties`).
pub struct Counts {
    pub g: usize,
    /// CSR over the analysed genes: rows `analyzed_barcode_inds`, then (separately) the empties.
    pub cells: (Vec<usize>, Vec<u32>, Vec<f32>),
    pub empties: (Vec<usize>, Vec<u32>, Vec<f32>),
}

fn rows_of(ds: &Dataset, barcodes: &[usize], gene_pos: &[u32]) -> (Vec<usize>, Vec<u32>, Vec<f32>) {
    let mut indptr = vec![0usize];
    let mut indices = Vec::new();
    let mut data = Vec::new();
    for &bc in barcodes {
        for t in ds.indptr[bc]..ds.indptr[bc + 1] {
            let gp = gene_pos[ds.indices[t] as usize];
            if gp != u32::MAX {
                indices.push(gp);
                data.push(ds.data[t] as f32);
            }
        }
        indptr.push(indices.len());
    }
    (indptr, indices, data)
}

impl Counts {
    pub fn new(ds: &Dataset) -> Counts {
        let mut gene_pos = vec![u32::MAX; ds.n_features];
        for (i, &gi) in ds.analyzed_gene_inds.iter().enumerate() {
            gene_pos[gi] = i as u32;
        }
        Counts { g: ds.analyzed_gene_inds.len(), cells: rows_of(ds, &ds.analyzed_barcode_inds, &gene_pos), empties: rows_of(ds, &ds.empty_barcode_inds, &gene_pos) }
    }

    fn fill(&self, m: &(Vec<usize>, Vec<u32>, Vec<f32>), row: usize, out: &mut [f32]) {
        for t in m.0[row]..m.0[row + 1] {
            out[m.1[t] as usize] = m.2[t];
        }
    }

    /// The dense batch: the cells' rows, then the empties' (`sparse_collate`).
    pub fn batch(&self, cell_rows: &[usize], empty_rows: &[usize]) -> Vec<f32> {
        let g = self.g;
        let b = cell_rows.len() + empty_rows.len();
        let mut x = crate::par::zeros(b * g);
        for (r, &row) in cell_rows.iter().enumerate() {
            self.fill(&self.cells, row, &mut x[r * g..(r + 1) * g]);
        }
        for (r, &row) in empty_rows.iter().enumerate() {
            let rr = cell_rows.len() + r;
            self.fill(&self.empties, row, &mut x[rr * g..(rr + 1) * g]);
        }
        x
    }
}

/// The result of training: the model and its learning curve (`model.loss`).
pub struct Trained {
    pub state: State,
    pub train_epoch: Vec<usize>,
    pub train_elbo: Vec<f64>,
    pub test_epoch: Vec<usize>,
    pub test_elbo: Vec<f64>,
    pub lr_epoch: Vec<usize>,
    pub lr_value: Vec<f64>,
    pub n_batches: usize,
    /// Seconds per epoch (training and, every 5th epoch, the test pass).
    pub epoch_seconds: Vec<f64>,
}

/// Step numbers of the draws' streams: training steps, test evaluations and the latents map.
const TEST_STREAM: u64 = 1 << 40;
const LATENTS_STREAM: u64 = 2 << 40;

fn step_draws(st: &State, stream: &Stream, b: usize) -> model::Noise {
    let p = &st.params;
    let phl = p[model::PHI_LOC][0].exp();
    let phs = p[model::PHI_SCALE][0].exp();
    let conc = (phl * phl) / (phs * phs);
    let sig = |u: f32| (1.0 / (1.0 + (-u).exp())).clamp(f32::MIN_POSITIVE, 1.0 - f32::EPSILON);
    let ra = 0.001 + 999.999 * sig(p[model::RHO_ALPHA][0]);
    let rb = 0.001 + 999.999 * sig(p[model::RHO_BETA][0]);
    draws::noise(stream, b, conc, (ra, rb))
}

fn rows(batch: &Batch, cells: &[usize], empties: &[usize]) -> (Vec<usize>, Vec<usize>) {
    (batch.cells.iter().map(|&i| cells[i]).collect(), batch.empties.iter().map(|&i| empties[i]).collect())
}

/// Trains from CellBender's initial state; `on_epoch(epoch, train_elbo, seconds)` after each epoch.
pub fn train<F: FnMut(usize, f64, f64)>(ds: &Dataset, k: &Consts, init: State, opt: &Options, mut on_epoch: F) -> Trained {
    crate::par::keep_memory();
    let counts = Counts::new(ds);
    let mut rng = NumpyRandom::new(crate::validate::RANDOM_SEED);
    let mut ld = Loaders::new(ds.analyzed_barcode_inds.len(), ds.empty_barcode_inds.len(), opt.fraction_empties, &mut rng);
    let n_batches = ld.train.pass(&mut rng).len();
    let mut st = init;
    let mut sched: Option<OneCycle> = None;
    let mut adam: Vec<AdamState> = st.params.iter().map(|t| AdamState::new(t.len())).collect();
    let mut out = Trained { state: st.clone(), train_epoch: Vec::new(), train_elbo: Vec::new(), test_epoch: Vec::new(), test_elbo: Vec::new(), lr_epoch: Vec::new(), lr_value: Vec::new(), n_batches, epoch_seconds: Vec::new() };
    let mut step: u64 = 0;
    let mut test_step: u64 = 0;
    let mut test_len: Option<usize> = None;
    for epoch in 1..=opt.epochs {
        let t0 = Instant::now();
        let mut epoch_loss = 0.0f64;
        let mut normalizer = 0.0f64;
        while let Some(batch) = ld.train.next_batch(&mut rng) {
            let (cr, er) = rows(&batch, &ld.train_rows, &ld.train_empty_rows);
            let t_b = Instant::now();
            let x = counts.batch(&cr, &er);
            let b = cr.len() + er.len();
            let stream = Stream::new(opt.seed, step);
            let nz = step_draws(&st, &stream, b);
            crate::par::prof::add("batch+draws", t_b);
            let t_ev = Instant::now();
            let draw = |c: &[f32]| draws::draw_epsilon(&stream, c);
            let mut ev = model::evaluate_mode(&st, k, &x, b, &nz, model::TRAIN, Some(&draw));
            crate::par::prof::add("evaluate", t_ev);
            if st.offset.is_none() {
                st.offset = Some(ev.offset);
            }
            // the decoder's running statistics (momentum 0.01)
            let m = model::DEC_BN_MOMENTUM as f64;
            for j in 0..model::H {
                st.dec.running_mean[j] = (m * ev.dec_bn_mean[j] as f64 + (1.0 - m) * st.dec.running_mean[j] as f64) as f32;
                st.dec.running_var[j] = (m * ev.dec_bn_var_unbiased[j] as f64 + (1.0 - m) * st.dec.running_var[j] as f64) as f32;
            }
            st.dec.num_batches_tracked += 1;
            // the optimisers and schedulers are built at the first step
            let sc = sched.get_or_insert_with(|| OneCycle::new(opt.learning_rate, n_batches * opt.epochs));
            let t_adam = Instant::now();
            for (i, gr) in ev.grads.iter_mut().enumerate() {
                adam_step(&mut st.params[i], gr, &mut adam[i], sc.lr, sc.beta1);
            }
            crate::par::prof::add("adam", t_adam);
            sc.step();
            epoch_loss += ev.loss as f64;
            normalizer += b as f64;
            step += 1;
        }
        let total = epoch_loss / normalizer;
        out.train_epoch.push(epoch);
        out.train_elbo.push(-total);
        out.lr_epoch.push(epoch);
        out.lr_value.push(sched.as_ref().map_or(opt.learning_rate, |s| s.lr));
        // len(test_loader): a pass of the test loader at the first check
        if test_len.is_none() {
            test_len = Some(ld.test.pass(&mut rng).len());
        }
        if test_len.unwrap() > 0 && epoch % opt.test_freq == 0 {
            let mut test_loss = 0.0f64;
            let mut normalizer = 0.0f64;
            while let Some(batch) = ld.test.next_batch(&mut rng) {
                let (cr, er) = rows(&batch, &ld.test_rows, &ld.test_empty_rows);
                let x = counts.batch(&cr, &er);
                let b = cr.len() + er.len();
                let stream = Stream::new(opt.seed, TEST_STREAM + test_step);
                let nz = step_draws(&st, &stream, b);
                let draw = |c: &[f32]| draws::draw_epsilon(&stream, c);
                let ev = model::evaluate_mode(&st, k, &x, b, &nz, Mode { decoder_train: false, grads: false }, Some(&draw));
                test_loss += ev.loss as f64;
                normalizer += b as f64;
                test_step += 1;
            }
            out.test_epoch.push(epoch);
            out.test_elbo.push(-(test_loss / normalizer));
        }
        let secs = t0.elapsed().as_secs_f64();
        out.epoch_seconds.push(secs);
        on_epoch(epoch, -total, secs);
    }
    out.state = st;
    out
}

/// The encoder's cell probabilities for every analysed droplet (`_get_latents_map`: batches of 500 in
/// order, the encoder in training mode with its dropout; a last batch of fewer than 4 droplets is
/// dropped, so those keep 0).
pub fn cell_probabilities(ds: &Dataset, k: &Consts, st: &State, seed: u64) -> Vec<f32> {
    let counts = Counts::new(ds);
    let n = ds.analyzed_barcode_inds.len();
    let mut p = vec![0.0f32; n];
    let mut start = 0usize;
    let mut batch_no = 0u64;
    while n - start >= crate::loaders::SMALLEST_ALLOWED_BATCH {
        let end = n.min(start + 500);
        let rows: Vec<usize> = (start..end).collect();
        let x = counts.batch(&rows, &[]);
        let b = rows.len();
        let stream = Stream::new(seed, LATENTS_STREAM + batch_no);
        let keep: Vec<f32> = (0..b as u64).map(|i| if stream.uniform(draws::Site::Dropout, i) < 0.5 { 1.0 } else { 0.0 }).collect();
        let py = model::cell_logits(st, k, &x, b, &keep);
        for (i, v) in py.iter().enumerate() {
            p[start + i] = 1.0 / (1.0 + (-v).exp());
        }
        start = end;
        batch_no += 1;
    }
    p
}
