//! Q6 (docs/PLAN.md D1 step 7; milestone M22): one of `.scDblscore`'s training calls, scDblFinder 1.24.10's
//! `.xgbtrain(preds[-w, ], d$type[-w], nrounds = 0.25, metric = "logloss", max_depth = 4, eta = 0.3)`,
//! then `predict(fit, as.matrix(preds))`, with the R side of xgboost 3.2.0.1 (`R/xgb.cv.R`,
//! `R/utils.R`, `R/callbacks.R`) and the `xgboost` crate for the library.
//!
//! - `xgb.cv(data = xgb.DMatrix(as.matrix(d2), label = ctype), nrounds = 200, nfold = 5,
//!   early_stopping_rounds = 2)`: the folds from R's stream (`generate.cv.folds`, stratified:
//!   `sample.int(n)`, then per class `sample.int(5, r)` and `sample.int(len)`); as in xgboost's
//!   `xgb.createFolds`, the folds are positions in the shuffled labels, used as rows without being
//!   mapped back. The test fold `k` is a slice of its rows; the training set the other folds' rows in
//!   fold order. Round by round, each fold's booster is updated and evaluated; R parses the C++ strings
//!   (`as.numeric`), takes each metric's `sd` and `rowMeans` over the folds, and stops once the test
//!   mean has not decreased (strictly) for 2 rounds.
//! - `nrounds = min(which(test mean <= test mean[best] + 0.25 * test sd[best]))`, `best` the first
//!   minimum of the test mean.
//! - `xgboost(x, y, nrounds, ...)` on all the training rows, then the probabilities of every row of
//!   `preds`.
//!
//! The boosters of one call share xgboost's engine (`rcompat::cxx::Mt19937`), each seeding it with 0
//! when first updated. Each round, the five folds' draws are made first, fold by fold on one thread, as
//! xgboost makes them (a tree's draws all come before it grows, and their number depends only on its
//! rows); then the five trees are grown and evaluated at once, on the `jobs` threads, each fold reading
//! only its own booster and data. So `jobs` changes no draw, sum or result. An empty training set (`preds[-integer(0), ]`) stops before any draw, as R's
//! call does; `.scDblscore` then keeps the previous score.

use rcompat::cxx::Mt19937;
use rcompat::ldouble::F80;
use rcompat::rng::RRng;
use rcompat::sample::sample_int;
use rcompat::summary::sd;
use xgboost::learner::IterRecord;
use xgboost::threads::for_each_mut;
use xgboost::{Begun, Booster, Cache, DMatrix, Params};

/// `.xgbtrain`'s settings on scDblFinder's path.
#[derive(Debug, Clone)]
pub struct XgbParams {
    pub nfold: usize,
    /// `nrounds` (`<= 1`: the share of the test sd)
    pub nrounds: f64,
    /// `xgb.cv`'s `nrounds`
    pub max_rounds: usize,
    pub early_stopping_rounds: usize,
    pub booster: Params,
}

impl XgbParams {
    /// scDblFinder's, reproducing `threads` threads in xgboost's reductions.
    pub fn scdblfinder(threads: usize) -> XgbParams {
        XgbParams { nfold: 5, nrounds: 0.25, max_rounds: 200, early_stopping_rounds: 2, booster: Params::scdblfinder(threads) }
    }
}

/// Everything one training call computes.
#[derive(Debug, Clone)]
pub struct XgbTrain {
    /// the folds: 0-based rows of the training set, each in increasing order
    pub folds: Vec<Vec<usize>>,
    /// per round, per fold: `EvalOneIter`'s string
    pub eval: Vec<Vec<String>>,
    /// per round: train mean, train sd, test mean, test sd (`res$evaluation_log`)
    pub log: Vec<[f64; 4]>,
    /// `best` (1-based)
    pub best: usize,
    /// the rounds of the final fit
    pub nrounds: usize,
    /// the CV boosters after the last round
    pub cv: Vec<Booster>,
    /// per fold, per round: the margins and gradient pairs (when asked for)
    pub cv_records: Vec<Vec<IterRecord>>,
    pub final_model: Booster,
    pub final_records: Vec<IterRecord>,
    /// the score: `predict(fit, as.matrix(preds))`
    pub predictions: Vec<f64>,
}

/// One CV fold's booster, data and caches, and its round's work.
struct Fold {
    booster: Booster,
    dtrain: DMatrix,
    dtest: DMatrix,
    c_train: Cache,
    c_test: Cache,
    begun: Option<Begun>,
    done: Option<(IterRecord, String)>,
}

/// `generate.cv.folds(nfold, n, stratified = TRUE, label, ...)` for labels 0/1 (`xgb.createFolds` on the
/// factor of the shuffled labels): the folds as R returns them, 0-based.
pub fn cv_folds(labels: &[f64], nfold: usize, rng: &mut RRng) -> Result<Vec<Vec<usize>>, String> {
    let n = labels.len();
    let err = |e: rcompat::sample::SampleError| e.to_string();
    let rnd_idx = sample_int(rng, n, n, false).map_err(err)?;
    let y: Vec<f64> = rnd_idx.iter().map(|&i| labels[i]).collect();
    let fold_vector: Vec<usize> = if nfold < n {
        // levels of factor(as.character(y)): the values present, in sorted order (here "0" < "1")
        let mut levels: Vec<f64> = Vec::new();
        for &v in &y {
            if v != 0.0 && v != 1.0 {
                return Err(format!("label {v}: only 0 and 1 are handled"));
            }
            if !levels.contains(&v) {
                levels.push(v);
            }
        }
        levels.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let mut fv = vec![0usize; n];
        for &lv in &levels {
            let pos: Vec<usize> = (0..n).filter(|&i| y[i] == lv).collect();
            let ni = pos.len();
            let mut seq: Vec<usize> = (0..ni / nfold).flat_map(|_| 1..=nfold).collect();
            if ni % nfold > 0 {
                seq.extend(sample_int(rng, nfold, ni % nfold, false).map_err(err)?.into_iter().map(|v| v + 1));
            }
            let perm = sample_int(rng, seq.len(), seq.len(), false).map_err(err)?;
            for (k, &i) in pos.iter().enumerate() {
                fv[i] = seq[perm[k]];
            }
        }
        fv
    } else {
        (1..=n).collect()
    };
    // split(seq(along = y), foldVector), names dropped: by fold value, positions increasing
    let mut values: Vec<usize> = fold_vector.clone();
    values.sort_unstable();
    values.dedup();
    Ok(values.iter().map(|&f| (0..n).filter(|&i| fold_vector[i] == f).collect()).collect())
}

/// `rowMeans` of an `r x c` column-major matrix: long double sums column by column, divided by `c`, rounded once.
fn row_means(x: &[f64], r: usize, c: usize) -> Vec<f64> {
    let mut acc = vec![F80::ZERO; r];
    for j in 0..c {
        for i in 0..r {
            acc[i] = acc[i].add_f64(x[i + j * r]);
        }
    }
    let p = F80::from_u64(c as u64);
    acc.into_iter().map(|a| (a / p).to_f64()).collect()
}

/// `xgb.iter.eval`'s parse: `strsplit(msg, '\\s+|:')[[1]][-1]` as name/value pairs, `as.numeric`.
fn parse_eval(msg: &str) -> Result<Vec<(String, f64)>, String> {
    let parts: Vec<&str> = msg.split(|c: char| c.is_whitespace() || c == ':').filter(|s| !s.is_empty()).collect();
    if parts.len() < 3 || parts.len() % 2 == 0 {
        return Err(format!("cannot parse {msg:?}"));
    }
    Ok(parts[1..].chunks(2).map(|p| (p[0].to_string(), rcompat::as_numeric(p[1]))).collect())
}

/// One training call. `preds` is the `n x m` feature matrix (column-major, NaN missing); `train_rows`
/// the rows of `preds[-w, ]` (0-based, increasing); `labels` their classes (1 for an artificial doublet).
/// `folds`, when given, replaces the folds drawn from `rng` (teacher forcing: R's own folds; `rng` is
/// then not used). `records` keeps every round's margins and gradient pairs. `jobs` threads share the work
/// without changing any result.
#[allow(clippy::too_many_arguments)]
pub fn xgbtrain(
    preds: &[f64],
    n: usize,
    m: usize,
    train_rows: &[usize],
    labels: &[f64],
    rng: &mut RRng,
    params: &XgbParams,
    folds: Option<&[Vec<usize>]>,
    records: bool,
    jobs: usize,
) -> Result<XgbTrain, String> {
    assert_eq!(preds.len(), n * m);
    assert_eq!(train_rows.len(), labels.len());
    let nt = train_rows.len();
    if nt == 0 {
        return Err("no training rows".into());
    }
    let mut x = vec![0.0f64; nt * m];
    for j in 0..m {
        for (r, &i) in train_rows.iter().enumerate() {
            x[r + j * nt] = preds[i + j * n];
        }
    }
    let dall = DMatrix::from_dense(&x, nt, m, labels)?;
    let folds: Vec<Vec<usize>> = match folds {
        Some(f) => f.to_vec(),
        None => {
            if params.nfold <= 1 {
                return Err("'nfold' must be > 1".into());
            }
            cv_folds(&dall.labels.iter().map(|&v| v as f64).collect::<Vec<_>>(), params.nfold, rng)?
        }
    };
    let k = folds.len();
    let mut cv: Vec<Fold> = (0..k)
        .map(|f| {
            let tr: Vec<usize> = (0..k).filter(|&g| g != f).flat_map(|g| folds[g].iter().copied()).collect();
            Fold {
                booster: Booster::new(params.booster.clone()),
                dtrain: dall.slice(&tr),
                dtest: dall.slice(&folds[f]),
                c_train: Cache::default(),
                c_test: Cache::default(),
                begun: None,
                done: None,
            }
        })
        .collect();
    let mut cv_records: Vec<Vec<IterRecord>> = vec![Vec::new(); k];
    let mut engine = Mt19937::new(0);
    let (mut eval, mut log) = (Vec::new(), Vec::new());
    let (mut best_score, mut best_iteration) = (f64::INFINITY, 1usize);
    for iteration in 1..=params.max_rounds {
        // every draw of the round, in fold order
        for fd in cv.iter_mut() {
            fd.begun = Some(fd.booster.begin_iter(&fd.dtrain, &mut fd.c_train, &mut engine, jobs)?);
        }
        // the trees and evaluations, the folds at once
        for_each_mut(&mut cv, jobs, |_, fd, share| {
            let rec = fd.booster.finish_iter(&fd.dtrain, fd.begun.take().unwrap(), share);
            let msg = fd.booster.eval_one_iter(iteration - 1, &mut [("train", &fd.dtrain, &mut fd.c_train), ("test", &fd.dtest, &mut fd.c_test)], share);
            fd.done = Some((rec, msg));
        });
        let mut msgs = Vec::with_capacity(k);
        for (f, fd) in cv.iter_mut().enumerate() {
            let (rec, msg) = fd.done.take().unwrap();
            if records {
                cv_records[f].push(rec);
            }
            msgs.push(msg);
        }
        // simplify2array: metrics x folds; .summarize.feval: sd per metric, rowMeans
        let parsed: Vec<Vec<(String, f64)>> = msgs.iter().map(|s| parse_eval(s)).collect::<Result<_, _>>()?;
        let nm = parsed[0].len();
        let mut mat = vec![0.0f64; nm * k];
        for (f, p) in parsed.iter().enumerate() {
            for (i, (_, v)) in p.iter().enumerate() {
                mat[i + f * nm] = *v;
            }
        }
        let sds: Vec<f64> = (0..nm).map(|i| sd(&(0..k).map(|f| mat[i + f * nm]).collect::<Vec<_>>(), false)).collect();
        let means = row_means(&mat, nm, k);
        if nm != 2 {
            return Err(format!("{nm} metrics in {:?}", msgs[0]));
        }
        log.push([means[0], sds[0], means[1], sds[1]]);
        eval.push(msgs);
        // xgb.cb.early.stop: the last metric (test-logloss), minimised
        let score = means[nm - 1];
        if score < best_score {
            best_score = score;
            best_iteration = iteration;
        } else if iteration - best_iteration >= params.early_stopping_rounds {
            break;
        }
    }
    // best <- which.min(e[, testm]); nrounds
    let mut best = 0usize;
    for (i, r) in log.iter().enumerate() {
        if r[2] < log[best][2] {
            best = i;
        }
    }
    let nrounds = if params.nrounds == 0.0 {
        best + 1
    } else if params.nrounds <= 1.0 {
        let ac = log[best][2] + params.nrounds * log[best][3];
        log.iter().position(|r| r[2] <= ac).ok_or("no round within the bound")? + 1
    } else {
        params.nrounds as usize
    };
    // xgboost(x, y, nrounds, ...): a new DMatrix of the training rows, one booster
    let dm = DMatrix::from_dense(&x, nt, m, labels)?;
    let mut fit = Booster::new(params.booster.clone());
    let mut c_fit = Cache::default();
    let mut final_records = Vec::new();
    for _ in 0..nrounds {
        let rec = fit.update_one_iter(&dm, &mut c_fit, &mut engine, jobs)?;
        if records {
            final_records.push(rec);
        }
    }
    let predictions = fit.predict_dense(preds, n, m, jobs);
    let cv = cv.into_iter().map(|fd| fd.booster).collect();
    Ok(XgbTrain { folds, eval, log, best: best + 1, nrounds, cv, cv_records, final_model: fit, final_records, predictions })
}
