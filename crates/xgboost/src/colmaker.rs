//! `grow_colmaker` (`src/tree/updater_colmaker.cc`), the exact tree method, with the split evaluator of
//! a tree without constraints (`src/tree/split_evaluator.h`) and `TrainParam`'s gain and weight
//! (`src/tree/param.h`): the same operations in the same types (float statistics of the gradient pairs
//! summed in double; gains and weights rounded to float where xgboost rounds them).
//!
//! What depends on the thread count is reproduced for `Params::threads`: the node statistics, summed per
//! thread over OpenMP's static split of the rows, then across threads. The split search runs feature
//! by feature on one thread: each thread's best split is combined by `SplitEntry::Update`, which prefers
//! the larger loss change and, on a tie, the lower feature index, so its result does not depend on which
//! thread searched which feature.

use crate::dmatrix::{DMatrix, SortedColumns};
use crate::param::Params;
use crate::threads::static_ranges;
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

/// One tree's `Builder`.
struct Builder<'a> {
    p: &'a Params,
    densities: &'a [f32],
    position: Vec<i32>,
    stemp: Vec<Vec<ThreadEntry>>,
    snode: Vec<NodeEntry>,
    qexpand: Vec<i32>,
}

impl<'a> Builder<'a> {
    fn init_data(&mut self, gpair: &[GradPair], rng: &mut Mt19937) {
        self.position = vec![0; gpair.len()];
        for (r, g) in gpair.iter().enumerate() {
            if g.1 < 0.0 {
                self.position[r] = !self.position[r];
            }
        }
        if self.p.subsample < 1.0 {
            let p = self.p.subsample as f64;
            for (r, g) in gpair.iter().enumerate() {
                if g.1 < 0.0 {
                    continue;
                }
                if !bernoulli(rng, p) {
                    self.position[r] = !self.position[r];
                }
            }
        }
        // MakeColumnSampler: `std::uint32_t seed = common::GlobalRandom()();` (all colsample = 1: unused)
        rng.next_u32();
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

    fn update_solution(&mut self, cols: &SortedColumns, ncol: usize, gpair: &[GradPair]) {
        let mut temp = std::mem::take(&mut self.stemp[0]);
        for fid in 0..ncol {
            let c = cols.col(fid);
            let ind = !c.is_empty() && c[0].fvalue == c[c.len() - 1].fvalue;
            // NeedForwardSearch (default_direction "learn", opt_dense_col 1), NeedBackwardSearch
            if self.densities[fid] < 1.0 && !ind {
                self.enumerate_split(c, 1, fid as u32, gpair, &mut temp);
            }
            self.enumerate_split(c, -1, fid as u32, gpair, &mut temp);
        }
        self.stemp[0] = temp;
    }

    fn find_split(&mut self, cols: &SortedColumns, ncol: usize, gpair: &[GradPair], tree: &mut RegTree) {
        self.update_solution(cols, ncol, gpair);
        // SyncBestSolution
        for &nid in &self.qexpand {
            for tid in 0..self.stemp.len() {
                let b = self.stemp[tid][nid as usize].best;
                self.snode[nid as usize].best.update_from(&b);
            }
        }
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
pub fn grow(p: &Params, dmat: &DMatrix, cols: &SortedColumns, densities: &[f32], gpair: &[GradPair], rng: &mut Mt19937, tree: &mut RegTree) {
    assert_eq!(gpair.len(), dmat.nrow);
    assert!(p.max_depth > 0, "exact tree method doesn't support unlimited depth.");
    let mut b = Builder { p, densities, position: Vec::new(), stemp: Vec::new(), snode: Vec::new(), qexpand: Vec::new() };
    b.init_data(gpair, rng);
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
