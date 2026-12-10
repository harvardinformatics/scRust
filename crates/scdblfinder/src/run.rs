//! The library entry point (docs/PLAN.md A3, D3; milestone M23): `scDblFinder(sce, BPPARAM =
//! SerialParam())` after `set.seed(12345)`, as the workflow's `scdblfinder.R` calls it, from counts
//! in memory to every output in memory, with no file I/O.
//!
//! The stages, in R's order (D1): `.checkSCE` and the warnings on the number of cells; the ks; the
//! features (Q1); the artificial doublets (Q2); `e`, its sizes and cxds2 (Q3); `.defaultProcessing`
//! (Q4); `.evaluateKNN` (Q5); `.scDblscore`'s rounds and training calls (Q6, Q7); the threshold and
//! the calls (Q8). Then `.scDblAddCD`'s columns, the selected features, and the singlets, the input's
//! RNA counts without the cells called doublets (the workflow's `subset()`).
//!
//! Two routes ([`Route`]): the RNA counts as given (the fixed workflow's call, `assay = "RNA"`), or
//! SCTransform's corrected counts made from them in memory (the call from before the fix, whose
//! default assay was SCT), for the interim check. The corrected counts are never written as 10x
//! data (A3).

use crate::cxds::{self, Sizes};
use crate::doublets::{self, ArtificialDoublets};
use crate::features::{self, InputCheck};
use crate::knn::{self, Knn};
use crate::processing;
use crate::score::{self, ScoreParams, Scored};
use crate::xgbtrain::XgbParams;
use rcompat::poisson::RPois;
use rcompat::RRng;
use scio::{CscMatrix, Counts};
use std::borrow::Cow;
use std::fmt;

/// scDblFinder's arguments on the workflow's path (D1's defaults), and the seed.
#[derive(Debug, Clone)]
pub struct Params {
    /// `set.seed(seed)` before the call (the workflow's 12345)
    pub seed: i32,
    /// `nfeatures` (1352)
    pub nfeatures: usize,
    /// `dims` (20)
    pub dims: usize,
    /// `includePCs` (19: PCs `1:19`, those below `ncol(pca)`)
    pub include_pcs: usize,
    /// `k` (`NULL`: `.defaultKnnKs`)
    pub k: Option<Vec<usize>>,
    /// `artificialDoublets` (`NULL`: `min(25000, max(1500, ceiling(0.8 n)))`; at most 2: a share of
    /// the cells)
    pub artificial_doublets: Option<f64>,
    /// `.scDblscore`'s: `dbr`, `dbr.sd`, `dbr.per1k`, `iter`, `unident.th`, `removeUnidentifiable`,
    /// `nrounds`, `max_depth`, and the thread count whose sums xgboost's port reproduces
    pub score: ScoreParams,
}

impl Params {
    /// scDblFinder 1.24.10's defaults, with xgboost's sums at `xgb_threads` threads (R's: 1).
    pub fn scdblfinder(xgb_threads: usize) -> Params {
        Params {
            seed: 12345,
            nfeatures: features::NFEATURES,
            dims: 20,
            include_pcs: 19,
            k: None,
            artificial_doublets: None,
            score: ScoreParams {
                dbr: None,
                dbr_sd: None,
                dbr_per1k: 0.008,
                iter: 3,
                unident_th: 0.2,
                remove_unidentifiable: true,
                xgb: XgbParams::scdblfinder(xgb_threads),
            },
        }
    }
}

/// Which counts scDblFinder is given.
#[derive(Debug, Clone)]
pub enum Route {
    /// the counts as given (the RNA assay)
    Rna,
    /// SCTransform's corrected counts (`correct()`), made from the counts with these parameters (the
    /// workflow's SCT assay before its fix)
    Sct(sctransform::SctParams),
}

impl Route {
    pub fn name(&self) -> &'static str {
        match self {
            Route::Rna => "rna",
            Route::Sct(_) => "sct",
        }
    }
}

/// Why a run stops.
#[derive(Debug)]
pub enum Error {
    Input(String),
    Stage { stage: &'static str, message: String },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Input(m) => f.write_str(m),
            Error::Stage { stage, message } => write!(f, "{stage}: {message}"),
        }
    }
}

impl std::error::Error for Error {}

fn stage(stage: &'static str) -> impl Fn(String) -> Error {
    move |message| Error::Stage { stage, message }
}

/// Sees each stage as it ends (for timings and memory).
pub trait Observer {
    fn phase(&mut self, _name: &str) {}
}

/// An observer that does nothing.
pub struct NoObserver;

impl Observer for NoObserver {}

/// `returnType = "table"`'s table: the real cells, then the artificial doublets.
#[derive(Debug, Clone)]
pub struct Table {
    /// the row names: the barcodes, then `rDbl.1`, ...
    pub names: Vec<String>,
    pub n_real: usize,
    /// `.evaluateKNN`'s columns (the neighbour lists themselves are dropped)
    pub knn: Knn,
    pub sizes: Sizes,
    pub cxds_score: Vec<f64>,
}

impl Table {
    pub fn len(&self) -> usize {
        self.names.len()
    }

    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    pub fn is_real(&self) -> Vec<bool> {
        (0..self.len()).map(|i| i < self.n_real).collect()
    }
}

/// Everything a run produces (every output file's content).
#[derive(Debug, Clone)]
pub struct Called {
    pub route: &'static str,
    pub params: Params,
    /// the cells, in input order
    pub barcodes: Vec<String>,
    /// the rows scDblFinder was given (the RNA counts' or the corrected counts'), by name
    /// (`rownames`: the features' second field), and whether `selFeatures` kept each
    pub feature_names: Vec<String>,
    pub selected: Vec<bool>,
    /// the RNA counts' rows
    pub n_features_rna: usize,
    pub check: InputCheck,
    pub ks: Vec<usize>,
    /// `artificialDoublets` as asked for (the message's number), and as made
    pub n_artificial_requested: usize,
    pub n_artificial: usize,
    /// `doNorm`, and the normalisation's warning if it stopped
    pub do_norm: bool,
    /// the messages and warnings of the call, in order: (`message` or `warning`, text)
    pub messages: Vec<(String, String)>,
    pub table: Table,
    pub scored: Scored,
    /// `.Random.seed` after the call
    pub rng_end: Vec<i32>,
    /// the input's counts without the cells called doublets, each column exactly as stored
    pub singlets: Counts,
}

impl Called {
    /// The real cells' calls (`true`: "doublet").
    pub fn doublets(&self) -> &[bool] {
        &self.scored.doublet[..self.table.n_real]
    }

    pub fn n_doublets(&self) -> usize {
        self.doublets().iter().filter(|&&d| d).count()
    }

    /// `levels(sce$scDblFinder.class)`: `relevel(as.factor(class), "singlet")`, so the levels present,
    /// "singlet" first ([`run`] stops, as R does, when no cell is a singlet).
    pub fn class_levels(&self) -> Vec<&'static str> {
        if self.n_doublets() > 0 {
            vec!["singlet", "doublet"]
        } else {
            vec!["singlet"]
        }
    }

    /// Whether each training call trained.
    pub fn trained(&self) -> Vec<bool> {
        self.scored.rounds.iter().map(|r| r.trained.is_some()).collect()
    }
}

/// The features' names: the second field of each feature line (R's `rownames`, as the reference
/// reads an export: `features[[2]]`), else the whole line.
pub fn feature_name(line: &str) -> &str {
    line.split('\t').nth(1).unwrap_or(line)
}

/// SCTransform's corrected counts from the RNA counts (`correct()`, `vst.flavor = "v2"`), as the
/// workflow's SCT assay holds them: the kept genes' rows in their order. Returns the matrix and the
/// rows' positions among the RNA counts' rows.
pub fn corrected_counts(counts: &CscMatrix, params: &sctransform::SctParams, threads: usize) -> Result<(CscMatrix, Vec<usize>), String> {
    let seed = params.seed_use.ok_or("the SCT route needs SCTransform's seed.use")?;
    let mut rng = RRng::new(seed);
    let started = sctransform::start(counts, params, &mut rng).map_err(|e| e.to_string())?;
    let sct = sctransform::finish_full(started, params, &mut rng, false, true, None, threads).map_err(|e| e.to_string())?;
    let c = sct.corrected.ok_or("correct() made no corrected counts")?;
    let genes = sct.setup.genes;
    let m = CscMatrix { nrow: c.ngenes, ncol: c.ncells, p: c.p, i: c.i, x: c.x.into_iter().map(|v| v as f64).collect() };
    m.validate().map_err(|e| format!("the corrected counts: {e}"))?;
    if genes.len() != m.nrow {
        return Err(format!("{} kept genes for {} corrected rows", genes.len(), m.nrow));
    }
    Ok((m, genes))
}

/// `as.character()` of a number in a message (R's 15 significant digits).
fn num(x: f64) -> String {
    rcompat::format::as_character(x)
}

/// Runs scDblFinder on `counts` (genes x cells, the RNA counts), by `route`. `threads` parallelises
/// the port's own work (the PCA's products, the neighbours) and changes no output; xgboost's sums
/// follow `params.score.xgb`'s thread count.
pub fn run(counts: Cow<'_, Counts>, params: &Params, route: &Route, threads: usize, obs: &mut dyn Observer) -> Result<Called, Error> {
    let n = counts.n_cells();
    {
        let mut seen = std::collections::HashSet::with_capacity(n);
        if let Some(b) = counts.barcodes.iter().find(|b| !seen.insert(b.as_str())) {
            return Err(Error::Input(format!("duplicated cell name {b} (scDblFinder would rename it with make.unique)")));
        }
    }
    let mut messages: Vec<(String, String)> = Vec::new();
    let warn = |m: &mut Vec<(String, String)>, t: &str| m.push(("warning".into(), t.into()));
    let say = |m: &mut Vec<(String, String)>, t: String| m.push(("message".into(), t));

    // the counts scDblFinder is given, and their rows' names
    let (sct_matrix, rows_named): (Option<CscMatrix>, Vec<String>) = match route {
        Route::Rna => (None, counts.feature_lines.iter().map(|l| feature_name(l).to_string()).collect()),
        Route::Sct(p) => {
            let (m, genes) = corrected_counts(&counts.matrix, p, threads).map_err(stage("SCTransform"))?;
            obs.phase("sctransform");
            (Some(m), genes.iter().map(|&g| feature_name(&counts.feature_lines[g]).to_string()).collect())
        }
    };
    let input: &CscMatrix = sct_matrix.as_ref().unwrap_or(&counts.matrix);

    // .checkSCE
    let check = features::check_input(input).map_err(Error::Input)?;
    if check.low_count_cells {
        warn(&mut messages, "Some cells in `sce` have an extremely low read counts; note that these could trigger errors and might best be filtered out");
    }
    if check.few_cells {
        warn(&mut messages, "scDblFinder might not work well with very low numbers of cells.");
    }
    if check.many_cells {
        // warning(..., immediate=TRUE): `immediate` is pasted into the message
        warn(&mut messages, "You are trying to run scDblFinder on a very large number of cells. If these are from different captures, please specify this using the `samples` argument.TRUE");
    }
    let ks = match &params.k {
        // .defaultKnnKs(k, n): k[k <= ceiling(n/2)]
        Some(k) => k.iter().copied().filter(|&v| v as f64 <= (n as f64 / 2.0).ceil()).collect(),
        None => features::default_knn_ks(n),
    };
    if ks.is_empty() {
        return Err(Error::Input("no k left for the kNN".into()));
    }
    // set.seed(12345); scDblFinder's own draws start at getArtificialDoublets (bpstart draws none)
    let mut rng = RRng::new(params.seed);
    let mut pois = RPois::new();

    // Q1: the features
    let sel = features::select_features(input, params.nfeatures);
    let mut selected = vec![false; input.nrow];
    for &r in &sel {
        selected[r] = true;
    }
    let x = if sel.len() == input.nrow && sel.iter().enumerate().all(|(k, &r)| k == r) { input.clone() } else { features::subset_rows(input, &sel) };
    drop(sct_matrix);
    obs.phase("features");

    // Q2: the artificial doublets
    let n_ad = match params.artificial_doublets {
        None => doublets::n_artificial(n),
        Some(a) if a <= 2.0 => ((a * n as f64).ceil() as usize).min(25000),
        Some(a) => a as usize,
    };
    say(&mut messages, format!("Creating ~{} artificial doublets...", num(n_ad as f64)));
    let ad = doublets::get_artificial_doublets(&x, n_ad, &mut rng, &mut pois).map_err(|e| Error::Stage { stage: "getArtificialDoublets", message: e.0 })?;
    let ArtificialDoublets { counts: dbl, .. } = ad;
    let n_art = dbl.ncol;
    obs.phase("artificial doublets");

    // Q3: e, its sizes, cxds2
    let e = cxds::bind_e(&x, &dbl);
    drop(x);
    drop(dbl);
    let sizes = cxds::sizes(&e);
    let which: Vec<usize> = (n..e.ncol).collect();
    let cx = cxds::cxds2(&e, &which);
    let cxds_score = cx.score;
    obs.phase("cxds");

    // Q4: .defaultProcessing
    say(&mut messages, "Dimensional reduction".into());
    let pr = processing::default_processing(&e, params.dims, &mut rng, threads).map_err(|e| stage("defaultProcessing")(e.to_string()))?;
    drop(e);
    if let Some(w) = &pr.norm_warning {
        warn(&mut messages, w);
    }
    let do_norm = pr.do_norm;
    let n_all = pr.ncells;
    let dims = pr.dims;
    let pca = pr.pca;
    obs.phase("processing");

    // Q5: .evaluateKNN
    say(&mut messages, "Evaluating kNN...".into());
    let is_doublet: Vec<bool> = (0..n_all).map(|j| j >= n).collect();
    let mut kn = knn::evaluate_knn(&pca, n_all, dims, &is_doublet, &ks, threads).map_err(stage("evaluateKNN"))?;
    // the neighbour lists are no output
    kn.index = Vec::new();
    kn.distance = Vec::new();
    obs.phase("knn");

    // Q6, Q7: .scDblscore
    say(&mut messages, "Training model...".into());
    // includePCs <- includePCs[includePCs < ncol(pca)]
    let n_pcs = params.include_pcs.min(dims.saturating_sub(1));
    let names = score::feature_names(&kn, n_pcs);
    let preds = score::training_matrix(&kn, &sizes.lsizes, &sizes.nfeatures, &sizes.n_above2, &cxds_score, &pca, n_pcs);
    drop(pca);
    let is_real: Vec<bool> = (0..n_all).map(|j| j < n).collect();
    let ratio = kn.ratios.last().map(|(_, r)| r.clone()).ok_or(Error::Input("no ratio.k column".into()))?;
    let scored = score::score(&is_real, preds, names, &ratio, &cxds_score, &params.score, &mut rng, threads).map_err(stage("scDblscore"))?;
    for (k, r) in scored.rounds.iter().enumerate() {
        say(&mut messages, format!("iter={}, {} cells excluded from training.", k, r.excluded.len()));
    }
    obs.phase("classifier");

    // Q8: the threshold and the calls
    let th = scored.threshold;
    say(&mut messages, format!("Threshold found:{}", num(rcompat::arith::round_digits(th, 3.0))));
    let nd = scored.doublet[..n].iter().filter(|&&d| d).count();
    let dbr = nd as f64 / n as f64;
    say(&mut messages, format!("{} ({}%) doublets called", nd, num(rcompat::arith::round_digits(100.0 * dbr, 1.0))));
    // .scDblAddCD: relevel(as.factor(class), "singlet") stops when no cell is a singlet
    if nd == n {
        return Err(Error::Stage { stage: "scDblAddCD", message: "'ref' must be an existing level (every cell was called a doublet)".into() });
    }

    let mut names: Vec<String> = counts.barcodes.clone();
    names.extend((1..=n_art).map(|k| format!("rDbl.{k}")));
    let table = Table { names, n_real: n, knn: kn, sizes, cxds_score };
    let rng_end = rng.random_seed();
    let barcodes = counts.barcodes.clone();
    let n_features_rna = counts.n_features();
    let keep: Vec<bool> = scored.doublet[..n].iter().map(|&d| !d).collect();
    let singlets = counts.into_owned().keep_cells(&keep);
    obs.phase("singlets");
    Ok(Called {
        route: route.name(),
        params: params.clone(),
        barcodes,
        feature_names: rows_named,
        selected,
        n_features_rna,
        check,
        ks,
        n_artificial_requested: n_ad,
        n_artificial: n_art,
        do_norm,
        messages,
        table,
        scored,
        rng_end,
        singlets,
    })
}
