//! CellBender's data loaders and their numpy draws (`data/dataprep.py`, `run.py:597–803`, `train.py`;
//! docs/PLAN.md H2 item 2), from the seed to the end of training:
//!
//! 1. `prep_sparse_data_for_training`: `rand(n) < 0.9` splits the analysed droplets into training and test,
//!    then `rand(n_empty) < 0.9` the empty pool;
//! 2. each `DataLoader` shuffles its index list when built (training, then test);
//! 3. `get_optimizer(n_batches=len(train_loader))` runs a full pass of the training loader: one
//!    `choice(empties, size, replace=True)` per batch, and a reshuffle when it runs out;
//! 4. each epoch: a pass of the training loader; at epoch 1, `len(test_loader)` runs a pass of the test
//!    loader; every 5th epoch, the test evaluation runs another.
//!
//! The GPU's draws (torch's CUDA stream) do not touch numpy's.

use crate::rng::NumpyRandom;

/// `consts.SMALLEST_ALLOWED_BATCH`.
pub const SMALLEST_ALLOWED_BATCH: usize = 4;
/// `consts.MAX_BATCH_SIZE`.
pub const MAX_BATCH_SIZE: usize = 256;
/// `consts.TRAINING_FRACTION`.
pub const TRAINING_FRACTION: f64 = 0.9;

/// One minibatch: rows of the loader's droplets, then rows of its empties.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Batch {
    pub cells: Vec<usize>,
    pub empties: Vec<usize>,
}

/// `DataLoader` (shuffled, with an empty pool).
#[derive(Clone, Debug)]
pub struct Loader {
    pub ind_list: Vec<usize>,
    pub empty_ind_list: Vec<usize>,
    pub ptr: usize,
    pub batch_size: usize,
    pub cell_batch_size: usize,
    pub fraction_empties: f64,
}

impl Loader {
    pub fn new(n: usize, n_empty: usize, batch_size: usize, fraction_empties: f64, rng: &mut NumpyRandom) -> Loader {
        let mut l = Loader {
            ind_list: (0..n).collect(),
            empty_ind_list: (0..n_empty).collect(),
            ptr: 0,
            batch_size,
            cell_batch_size: (batch_size as f64 * (1.0 - fraction_empties)) as usize,
            fraction_empties,
        };
        l.reset(rng);
        l
    }

    fn reset(&mut self, rng: &mut NumpyRandom) {
        rng.shuffle(&mut self.ind_list);
        self.ptr = 0;
    }

    /// `__next__`.
    pub fn next_batch(&mut self, rng: &mut NumpyRandom) -> Option<Batch> {
        let remaining = self.ind_list.len() - self.ptr;
        if remaining < SMALLEST_ALLOWED_BATCH {
            self.reset(rng);
            return None;
        }
        let next = self.ind_list.len().min(self.ptr + self.cell_batch_size);
        let cells = self.ind_list[self.ptr..next].to_vec();
        let n_empties = (cells.len() as f64 * (self.fraction_empties / (1.0 - self.fraction_empties))) as usize;
        let empties = if !self.empty_ind_list.is_empty() { rng.choice_replace(&self.empty_ind_list, n_empties) } else { Vec::new() };
        self.ptr = next;
        Some(Batch { cells, empties })
    }

    /// One pass of `for batch in loader`, returning the batches.
    pub fn pass(&mut self, rng: &mut NumpyRandom) -> Vec<Batch> {
        let mut out = Vec::new();
        while let Some(b) = self.next_batch(rng) {
            out.push(b);
        }
        out
    }
}

/// The training/test split and the two loaders, as `run_inference` builds them.
#[derive(Clone, Debug)]
pub struct Loaders {
    /// Rows of the analysed droplets (in `analyzed_barcode_inds` order) for training and test.
    pub train_rows: Vec<usize>,
    pub test_rows: Vec<usize>,
    /// Rows of the empty pool for training and test.
    pub train_empty_rows: Vec<usize>,
    pub test_empty_rows: Vec<usize>,
    pub train: Loader,
    pub test: Loader,
}

impl Loaders {
    /// `batch_size = int(min(256, 0.9 * n / 2))` and `prep_sparse_data_for_training`.
    pub fn new(n_analyzed: usize, n_empty: usize, fraction_empties: f64, rng: &mut NumpyRandom) -> Loaders {
        let batch_size = (MAX_BATCH_SIZE as f64).min(TRAINING_FRACTION * n_analyzed as f64 / 2.0) as usize;
        let mask = rng.rand(n_analyzed);
        let train_rows: Vec<usize> = (0..n_analyzed).filter(|&i| mask[i] < TRAINING_FRACTION).collect();
        let test_rows: Vec<usize> = (0..n_analyzed).filter(|&i| !(mask[i] < TRAINING_FRACTION)).collect();
        let mask_e = rng.rand(n_empty);
        let train_empty_rows: Vec<usize> = (0..n_empty).filter(|&i| mask_e[i] < TRAINING_FRACTION).collect();
        let test_empty_rows: Vec<usize> = (0..n_empty).filter(|&i| !(mask_e[i] < TRAINING_FRACTION)).collect();
        let train = Loader::new(train_rows.len(), train_empty_rows.len(), batch_size, fraction_empties, rng);
        let test = Loader::new(test_rows.len(), test_empty_rows.len(), batch_size, fraction_empties, rng);
        Loaders { train_rows, test_rows, train_empty_rows, test_empty_rows, train, test }
    }
}

/// The numpy stream through training: the loaders, then `epochs` epochs. `hook` sees the state at each
/// point CellBender's instrumented run dumped it.
pub enum Point<'a> {
    /// After the loaders are built (`after_loaders`).
    AfterLoaders(&'a Loaders),
    /// After `len(train_loader)` (`before_training`); the number of training batches.
    BeforeTraining(usize),
    /// At an epoch's start and end (around `train_epoch`).
    EpochStart(usize, &'a Loader),
    EpochEnd(usize),
}

/// Runs the stream; returns the loaders and the number of training batches per epoch.
pub fn run_stream<F: FnMut(Point, &NumpyRandom)>(n_analyzed: usize, n_empty: usize, fraction_empties: f64, epochs: usize, rng: &mut NumpyRandom, mut hook: F) -> (Loaders, usize) {
    let mut l = Loaders::new(n_analyzed, n_empty, fraction_empties, rng);
    hook(Point::AfterLoaders(&l), rng);
    let n_batches = l.train.pass(rng).len();
    hook(Point::BeforeTraining(n_batches), rng);
    let mut test_len: Option<usize> = None;
    for epoch in 1..=epochs {
        hook(Point::EpochStart(epoch, &l.train), rng);
        l.train.pass(rng);
        hook(Point::EpochEnd(epoch), rng);
        if test_len.is_none() {
            test_len = Some(l.test.pass(rng).len());
        }
        if test_len.unwrap() > 0 && epoch % 5 == 0 {
            l.test.pass(rng);
        }
    }
    (l, n_batches)
}
