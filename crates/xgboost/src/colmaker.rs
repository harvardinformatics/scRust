//! `grow_colmaker` (`src/tree/updater_colmaker.cc`), the exact tree method, with the split evaluator of
//! a tree without constraints (`src/tree/split_evaluator.h`) and `TrainParam`'s gain and weight
//! (`src/tree/param.h`): the same operations in the same types (float statistics of the gradient pairs
//! summed in double; gains and weights rounded to float where xgboost rounds them).
//!
//! What depends on the thread count is reproduced for `Params::threads`: the node statistics, summed per
//! thread over OpenMP's static split of the rows, then across threads.
//!
//! The split search does not depend on it, and runs on the port's own threads (`jobs`): each feature's
//! sorted column is scanned on one thread, in xgboost's order, from a fresh entry per node, and the
//! features' best splits are combined in feature order by `SplitEntry::Update`. That equals xgboost's
//! scan of every feature on one thread with one entry per node: within a feature every candidate has the
//! same index, so the entry keeps the first candidate of the largest loss change, and it replaces the
//! earlier features' best (of a lower index) only when strictly larger; an entry left at its default
//! (no candidate above 0) replaces nothing. The result therefore does not depend on `jobs`.

use crate::dmatrix::{DMatrix, SortedColumns};
use crate::param::Params;
use crate::threads::{for_each_mut, static_ranges};
use std::sync::atomic::{AtomicUsize, Ordering};
use crate::tree::RegTree;
use crate::RT_EPS;
use rcompat::cxx::{bernoulli, Mt19937};

/// `GradientPair`: float gradient and hessian.
pub type GradPair = (f32, f32);

/// `GradStats`: the sums in double.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct GradStats {
    pub sum_grad: f64,
    pub sum_hess: f64,
}

impl GradStats {
    fn add_pair(&mut self, p: GradPair) {
        self.sum_grad += p.0 as f64;
        self.sum_hess += p.1 as f64;
    }
    fn add(&mut self, b: &GradStats) {
        self.sum_grad += b.sum_grad;
        self.sum_hess += b.sum_hess;
    }
    fn set_substract(&mut self, a: &GradStats, b: &GradStats) {
        self.sum_grad = a.sum_grad - b.sum_grad;
        self.sum_hess = a.sum_hess - b.sum_hess;
    }
    fn empty(&self) -> bool {
        self.sum_hess == 0.0
    }
}

/// `SplitEntry`.
#[derive(Debug, Clone, Copy, Default)]
struct SplitEntry {
    loss_chg: f32,
    sindex: u32,
    split_value: f32,
    left_sum: GradStats,
    right_sum: GradStats,
}

impl SplitEntry {
    fn split_index(&self) -> u32 {
        self.sindex & ((1u32 << 31) - 1)
    }
    fn default_left(&self) -> bool {
        self.sindex >> 31 != 0
    }
    fn need_replace(&self, new_loss_chg: f32, split_index: u32) -> bool {
        if new_loss_chg.is_infinite() {
            false
        } else if self.split_index() <= split_index {
            new_loss_chg > self.loss_chg
        } else {
            !(self.loss_chg > new_loss_chg)
        }
    }
    fn update_from(&mut self, e: &SplitEntry) -> bool {
        if self.need_replace(e.loss_chg, e.split_index()) {
            *self = *e;
            true
        } else {
            false
        }
    }
    #[allow(clippy::too_many_arguments)]
    fn update(&mut self, new_loss_chg: f32, split_index: u32, new_split_value: f32, default_left: bool, left: &GradStats, right: &GradStats) -> bool {
        if self.need_replace(new_loss_chg, split_index) {
            self.loss_chg = new_loss_chg;
            let mut s = split_index;
            if default_left {
                s |= 1u32 << 31;
            }
            self.sindex = s;
            self.split_value = new_split_value;
            self.left_sum = *left;
            self.right_sum = *right;
            true
        } else {
            false
        }
    }
}

/// `ThresholdL1(w, alpha)` in double.
fn threshold_l1(w: f64, alpha: f32) -> f64 {
    let a = alpha as f64;
    if w > a {
        return w - a;
    }
    if w < -a {
        return w + a;
    }
    0.0
}

/// `tree::CalcWeight<TrainParam, double>`.
fn calc_weight_f64(p: &Params, sum_grad: f64, sum_hess: f64) -> f64 {
    if sum_hess < p.min_child_weight as f64 || sum_hess <= 0.0 {
        return 0.0;
    }
    let mut dw = -threshold_l1(sum_grad, p.reg_alpha) / (sum_hess + p.reg_lambda as f64);
    if p.max_delta_step != 0.0 && dw.abs() > p.max_delta_step as f64 {
        dw = (p.max_delta_step as f64).copysign(dw);
    }
    dw
}

/// The evaluator's `CalcWeight` (no constraint): the double weight, rounded to float.
pub fn calc_weight(p: &Params, s: &GradStats) -> f32 {
    calc_weight_f64(p, s.sum_grad, s.sum_hess) as f32
}

/// The evaluator's `CalcGainGivenWeight` (no constraint, `max_delta_step = 0`): `Divide(float, float)` of
/// the squared thresholded gradient and `hess + lambda`, each rounded to float first.
fn calc_gain_given_weight(p: &Params, s: &GradStats, w: f32) -> f32 {
    if s.sum_hess <= 0.0 {
        return 0.0;
    }
    if p.max_delta_step == 0.0 {
        let g = threshold_l1(s.sum_grad, p.reg_alpha);
        let a = (g * g) as f32;
        let b = (s.sum_hess + p.reg_lambda as f64) as f32;
        return a / b;
    }
    // tree::CalcGainGivenWeight<ParamT, float>
    let (g, h) = (s.sum_grad as f32, s.sum_hess as f32);
    -(2.0f32 * g * w + (h + p.reg_lambda) * (w * w))
}

/// The evaluator's `CalcGain`.
fn calc_gain(p: &Params, s: &GradStats) -> f32 {
    calc_gain_given_weight(p, s, calc_weight(p, s))
}

/// The evaluator's `CalcSplitGain` (no constraint).
fn calc_split_gain(p: &Params, left: &GradStats, right: &GradStats) -> f32 {
    let wl = calc_weight(p, left);
    let wr = calc_weight(p, right);
    calc_gain_given_weight(p, left, wl) + calc_gain_given_weight(p, right, wr)
}

#[derive(Debug, Clone, Copy, Default)]
struct ThreadEntry {
    stats: GradStats,
    last_fvalue: f32,
    best: SplitEntry,
}

#[derive(Debug, Clone, Copy, Default)]
struct NodeEntry {
    stats: GradStats,
    root_gain: f32,
    weight: f32,
    best: SplitEntry,
}

/// `SamplePosition::Decode`.
fn decode(x: i32) -> i32 {
    if x < 0 {
        !x
    } else {
        x
    }
}

/// Below this many column entries per depth the split search stays on one thread (thread start-up would
/// cost more than the scan).
const MIN_PARALLEL_ENTRIES: usize = 1 << 15;

/// The start of `ColMaker::Builder::InitData`: each row's position (0, the root; `~0` for a row left out),
/// with the subsample's draws: a Bernoulli per row of non-negative hessian, then the column sampler's seed
/// (`MakeColumnSampler`: `common::GlobalRandom()()`, unused with every colsample 1). These are a tree's
/// only draws on the engine, made before it grows, and their number depends only on the rows.
pub fn sample(p: &Params, gpair: &[GradPair], rng: &mut Mt19937) -> Vec<i32> {
    let mut position = vec![0; gpair.len()];
    for (r, g) in gpair.iter().enumerate() {
        if g.1 < 0.0 {
            position[r] = !position[r];
        }
    }
    if p.subsample < 1.0 {
        let q = p.subsample as f64;
        for (r, g) in gpair.iter().enumerate() {
            if g.1 < 0.0 {
                continue;
            }
            if !bernoulli(rng, q) {
                position[r] = !position[r];
            }
        }
    }
    rng.next_u32();
    position
}

/// One tree's `Builder`.
struct Builder<'a> {
    p: &'a Params,
    jobs: usize,
    densities: &'a [f32],
    position: Vec<i32>,
    stemp: Vec<Vec<ThreadEntry>>,
    snode: Vec<NodeEntry>,
    qexpand: Vec<i32>,
}

impl<'a> Builder<'a> {
    /// The rest of `InitData`, from the positions [`sample`] drew.
    fn init_data(&mut self, position: Vec<i32>) {
        self.position = position;
        self.stemp = vec![Vec::new(); self.p.threads.max(1)];
        self.qexpand = vec![0];
    }

    fn init_new_node(&mut self, qexpand: &[i32], gpair: &[GradPair], tree: &RegTree) {
        let n_nodes = tree.num_nodes();
        for s in self.stemp.iter_mut() {
            s.resize(n_nodes, ThreadEntry::default());
        }
        self.snode.resize(n_nodes, NodeEntry::default());
        for (tid, range) in static_ranges(gpair.len(), self.stemp.len()).into_iter().enumerate() {
            for r in range {
                let pos = self.position[r];
                if pos < 0 {
                    continue;
                }
                self.stemp[tid][pos as usize].stats.add_pair(gpair[r]);
            }
        }
        for &nid in qexpand {
            let mut stats = GradStats::default();
            for s in &self.stemp {
                stats.add(&s[nid as usize].stats);
            }
            self.snode[nid as usize].stats = stats;
        }
        for &nid in qexpand {
            let s = self.snode[nid as usize].stats;
            self.snode[nid as usize].weight = calc_weight(self.p, &s);
            self.snode[nid as usize].root_gain = calc_gain(self.p, &s);
        }
    }

    fn update_enumeration(&self, temp: &mut [ThreadEntry], nid: i32, g: GradPair, fvalue: f32, d_step: i32, fid: u32) {
        let mcw = self.p.min_child_weight as f64;
        let node = &self.snode[nid as usize];
        let e = &mut temp[nid as usize];
        if e.stats.empty() {
            e.stats.add_pair(g);
            e.last_fvalue = fvalue;
        } else {
            if fvalue != e.last_fvalue && e.stats.sum_hess >= mcw {
                let mut c = GradStats::default();
                c.set_substract(&node.stats, &e.stats);
                if c.sum_hess >= mcw {
                    let proposed = (fvalue + e.last_fvalue) * 0.5f32;
                    let value = if proposed == fvalue { e.last_fvalue } else { proposed };
                    if d_step == -1 {
                        let loss_chg = calc_split_gain(self.p, &c, &e.stats) - node.root_gain;
                        let st = e.stats;
                        e.best.update(loss_chg, fid, value, true, &c, &st);
                    } else {
                        let loss_chg = calc_split_gain(self.p, &e.stats, &c) - node.root_gain;
                        let st = e.stats;
                        e.best.update(loss_chg, fid, value, false, &st, &c);
                    }
                }
            }
            e.stats.add_pair(g);
            e.last_fvalue = fvalue;
        }
    }

    fn enumerate_split(&self, col: &[crate::dmatrix::Entry], d_step: i32, fid: u32, gpair: &[GradPair], temp: &mut [ThreadEntry]) {
        for &nid in &self.qexpand {
            temp[nid as usize].stats = GradStats::default();
        }
        let n = col.len();
        for k in 0..n {
            let e = if d_step > 0 { &col[k] } else { &col[n - 1 - k] };
            let nid = self.position[e.index as usize];
            if nid < 0 {
                continue;
            }
            self.update_enumeration(temp, nid, gpair[e.index as usize], e.fvalue, d_step, fid);
        }
        let mcw = self.p.min_child_weight as f64;
        for &nid in &self.qexpand {
            let node = &self.snode[nid as usize];
            let e = &mut temp[nid as usize];
            let mut c = GradStats::default();
            c.set_substract(&node.stats, &e.stats);
            if e.stats.sum_hess >= mcw && c.sum_hess >= mcw {
                let gap = e.last_fvalue.abs() + RT_EPS;
                let delta = if d_step == 1 { gap } else { -gap };
                let st = e.stats;
                if d_step == -1 {
                    let loss_chg = calc_split_gain(self.p, &c, &st) - node.root_gain;
                    e.best.update(loss_chg, fid, e.last_fvalue + delta, true, &c, &st);
                } else {
                    let loss_chg = calc_split_gain(self.p, &st, &c) - node.root_gain;
                    e.best.update(loss_chg, fid, e.last_fvalue + delta, false, &st, &c);
                }
            }
        }
    }

    /// One feature's scans (`UpdateSolution`'s body for `fid`), from a fresh entry per node: the best
    /// split of each node of `qexpand`, in its order.
    fn search_feature(&self, cols: &SortedColumns, fid: usize, gpair: &[GradPair], temp: &mut [ThreadEntry]) -> Vec<SplitEntry> {
        for &nid in &self.qexpand {
            temp[nid as usize] = ThreadEntry::default();
        }
        let c = cols.col(fid);
        let ind = !c.is_empty() && c[0].fvalue == c[c.len() - 1].fvalue;
        // NeedForwardSearch (default_direction "learn", opt_dense_col 1), NeedBackwardSearch
        if self.densities[fid] < 1.0 && !ind {
            self.enumerate_split(c, 1, fid as u32, gpair, temp);
        }
        self.enumerate_split(c, -1, fid as u32, gpair, temp);
        self.qexpand.iter().map(|&nid| temp[nid as usize].best).collect()
    }

    /// `UpdateSolution` then `SyncBestSolution`: every feature searched (on up to `jobs` threads, features
    /// taken in turn), the bests combined into each node's in feature order.
    fn update_solution(&mut self, cols: &SortedColumns, ncol: usize, gpair: &[GradPair], n_nodes: usize) {
        let entries = cols.data.len();
        let workers = if entries < MIN_PARALLEL_ENTRIES { 1 } else { self.jobs.min(ncol).max(1) };
        let mut found: Vec<Vec<SplitEntry>> = vec![Vec::new(); ncol];
        if workers == 1 {
            let mut temp = vec![ThreadEntry::default(); n_nodes];
            for (fid, out) in found.iter_mut().enumerate() {
                *out = self.search_feature(cols, fid, gpair, &mut temp);
            }
        } else {
            let next = AtomicUsize::new(0);
            let this = &*self;
            let mut parts: Vec<Vec<(usize, Vec<SplitEntry>)>> = vec![Vec::new(); workers];
            for_each_mut(&mut parts, workers, |_, part, _| {
                let mut temp = vec![ThreadEntry::default(); n_nodes];
                loop {
                    let fid = next.fetch_add(1, Ordering::Relaxed);
                    if fid >= ncol {
                        break;
                    }
                    part.push((fid, this.search_feature(cols, fid, gpair, &mut temp)));
                }
            });
            for (fid, b) in parts.into_iter().flatten() {
                found[fid] = b;
            }
        }
        for bests in &found {
            for (k, &nid) in self.qexpand.iter().enumerate() {
                self.snode[nid as usize].best.update_from(&bests[k]);
            }
        }
    }

    fn find_split(&mut self, cols: &SortedColumns, ncol: usize, gpair: &[GradPair], tree: &mut RegTree) {
        self.update_solution(cols, ncol, gpair, tree.num_nodes());
        let lr = self.p.learning_rate;
        for &nid in &self.qexpand {
            let e = self.snode[nid as usize];
            if e.best.loss_chg > RT_EPS {
                let lw = calc_weight(self.p, &e.best.left_sum) * lr;
                let rw = calc_weight(self.p, &e.best.right_sum) * lr;
                tree.expand_node(
                    nid,
                    e.best.split_index(),
                    e.best.split_value,
                    e.best.default_left(),
                    e.weight,
                    lw,
                    rw,
                    e.best.loss_chg,
                    e.stats.sum_hess as f32,
                    e.best.left_sum.sum_hess as f32,
                    e.best.right_sum.sum_hess as f32,
                    0,
                );
            } else {
                tree.set_leaf(nid, e.weight * lr);
            }
        }
    }

    fn set_encode_position(&mut self, r: usize, nid: i32) {
        let invalid = self.position[r] < 0;
        self.position[r] = if invalid { !nid } else { nid };
    }

    fn reset_position(&mut self, cols: &SortedColumns, tree: &RegTree) {
        // SetNonDefaultPosition
        let mut fsplits: Vec<u32> = self.qexpand.iter().filter(|&&n| !tree.node(n).is_leaf()).map(|&n| tree.node(n).split_index()).collect();
        fsplits.sort_unstable();
        fsplits.dedup();
        for &fid in &fsplits {
            for e in cols.col(fid as usize) {
                let r = e.index as usize;
                let nid = decode(self.position[r]);
                let n = tree.node(nid);
                if !n.is_leaf() && n.split_index() == fid {
                    let child = if e.fvalue < n.split_cond() { n.left_child() } else { n.right_child() };
                    self.set_encode_position(r, child);
                }
            }
        }
        for r in 0..self.position.len() {
            let nid = decode(self.position[r]);
            let n = tree.node(nid);
            if n.is_leaf() {
                if n.right_child() == -1 {
                    self.position[r] = !nid;
                }
            } else {
                let child = if n.default_left() { n.left_child() } else { n.right_child() };
                self.set_encode_position(r, child);
            }
        }
    }
}

/// `ColMaker::Update` on one tree: grows `tree` (a new single leaf) from the gradient pairs of `dmat`'s
/// rows, drawing the subsample and the column sampler's seed from `rng` (xgboost's global engine).
#[allow(clippy::too_many_arguments)]
pub fn grow(p: &Params, dmat: &DMatrix, cols: &SortedColumns, densities: &[f32], gpair: &[GradPair], rng: &mut Mt19937, tree: &mut RegTree, jobs: usize) {
    let position = sample(p, gpair, rng);
    grow_sampled(p, dmat, cols, densities, gpair, position, tree, jobs);
}

/// [`grow`] from the positions [`sample`] drew, the split search on up to `jobs` threads.
#[allow(clippy::too_many_arguments)]
pub fn grow_sampled(p: &Params, dmat: &DMatrix, cols: &SortedColumns, densities: &[f32], gpair: &[GradPair], position: Vec<i32>, tree: &mut RegTree, jobs: usize) {
    assert_eq!(gpair.len(), dmat.nrow);
    assert_eq!(position.len(), dmat.nrow);
    assert!(p.max_depth > 0, "exact tree method doesn't support unlimited depth.");
    let mut b = Builder { p, jobs: jobs.max(1), densities, position: Vec::new(), stemp: Vec::new(), snode: Vec::new(), qexpand: Vec::new() };
    b.init_data(position);
    let q0 = b.qexpand.clone();
    b.init_new_node(&q0, gpair, tree);
    for _depth in 0..p.max_depth {
        b.find_split(cols, dmat.ncol, gpair, tree);
        b.reset_position(cols, tree);
        let mut newnodes = Vec::new();
        for &nid in &b.qexpand {
            if !tree.node(nid).is_leaf() {
                newnodes.push(tree.node(nid).left_child());
                newnodes.push(tree.node(nid).right_child());
            }
        }
        b.init_new_node(&newnodes, gpair, tree);
        b.qexpand = newnodes;
        if b.qexpand.is_empty() {
            break;
        }
    }
    for &nid in &b.qexpand {
        tree.set_leaf(nid, b.snode[nid as usize].weight * p.learning_rate);
    }
    for nid in 0..tree.num_nodes() {
        let s = b.snode[nid];
        let st = tree.stat_mut(nid as i32);
        st.loss_chg = s.best.loss_chg;
        st.base_weight = s.weight;
        st.sum_hess = s.stats.sum_hess as f32;
    }
}
