//! The library entry point (docs/PLAN.md A3, G3; milestone M44): SoupX as the workflow's `soupx.R` calls it,
//! from typed inputs in memory to typed outputs in memory, with no file I/O. `scrust-soupx` is a thin layer
//! that reads the inputs, calls [`run`] and writes [`crate::output`]'s files.

use nmath::rng::RRng;
use rcollate::Collator;
use scio::counts::Counts;
use scio::sparse::CscMatrix;

use crate::adjust::{adjust_by_cells, adjust_by_clusters, round_to_int, Adjusted};
use crate::estimate::{estimate_contamination, set_contamination_fraction, Contamination, Log, Params};
use crate::profile::{cell_totals, SoupProfile};

/// How the contamination fraction is set.
#[derive(Debug, Clone, PartialEq)]
pub enum Rho {
    /// `autoEstCont`, with the workflow's fallback to `forceAccept` (the workflow's call).
    Auto(Params),
    /// `setContaminationFraction(sc, rho, forceAccept)`, by hand.
    Given { rho: f64, force_accept: bool },
}

/// [`run`]'s parameters.
#[derive(Debug, Clone, PartialEq)]
pub struct RunParams {
    pub rho: Rho,
    /// `adjustCounts` through the clusters (the workflow's), or cell by cell (`clusters = FALSE`).
    pub adjust_by_clusters: bool,
    /// The seed `set.seed` gets before `autoEstCont` (the workflow's: 12345); the rounding draws from it.
    pub seed: i32,
    /// LC_COLLATE of the R session to reproduce (the workflow's: en_US.UTF-8, through ICU).
    pub collate: String,
}

impl RunParams {
    /// The workflow's call.
    pub fn workflow() -> RunParams {
        RunParams { rho: Rho::Auto(Params::default()), adjust_by_clusters: true, seed: 12345, collate: "en_US.UTF-8".into() }
    }
}

/// Everything the files hold.
#[derive(Debug, Clone)]
pub struct Corrected {
    pub feature_lines: Vec<String>,
    pub barcodes: Vec<String>,
    /// Read10X's row names (the symbols made unique).
    pub rownames: Vec<String>,
    /// Each cell's cluster, as given.
    pub clusters: Vec<String>,
    pub n_umis: Vec<f64>,
    pub soup: SoupProfile,
    /// `autoEstCont`'s fit and log ([`Rho::Auto`]).
    pub estimate: Option<Contamination>,
    /// What was printed when the fraction was given by hand ([`Rho::Given`]).
    pub given_log: Option<Log>,
    pub rho: f64,
    pub adjusted: Adjusted,
    /// `adjustCounts(roundToInt = TRUE)`: the workflow's corrected counts.
    pub corrected: CscMatrix,
    /// `.Random.seed` after the rounding.
    pub random_seed: Vec<i32>,
    pub params: RunParams,
}

/// SoupX on the cells' counts (`toc`, a 10x directory read into [`Counts`]), the soup profile of the raw
/// matrix (made by the caller, streamed: [`crate::profile::SoupBuilder`]) and each cell's cluster.
pub fn run(counts: &Counts, soup: SoupProfile, clusters: Vec<String>, p: &RunParams) -> Result<Corrected, String> {
    if clusters.len() != counts.n_cells() {
        return Err(format!("{} clusters for {} cells", clusters.len(), counts.n_cells()));
    }
    if soup.est.len() != counts.n_features() {
        return Err("the soup profile's features are not the counts'".into());
    }
    let coll = Collator::for_locale(&p.collate)?;
    let symbols: Vec<String> = counts.feature_lines.iter().map(|l| l.split('\t').nth(1).unwrap_or("").to_string()).collect();
    let rownames = scio::features::make_unique(&symbols);
    let toc = &counts.matrix;
    let n_umis = cell_totals(toc);
    // the contamination fraction
    let (estimate, given_log, rho) = match &p.rho {
        Rho::Auto(params) => {
            let c = estimate_contamination(toc, &rownames, &clusters, &soup, params, &coll)?;
            let rho = c.rho;
            (Some(c), None, rho)
        }
        Rho::Given { rho, force_accept } => {
            let mut log = Log::default();
            let r = set_contamination_fraction(*rho, *force_accept, &mut log)?;
            (None, Some(log), r)
        }
    };
    let rho_cells = vec![rho; toc.ncol];
    // the correction
    let adjusted = if p.adjust_by_clusters {
        let levels = coll.factor_levels(&clusters);
        let pos: std::collections::HashMap<&str, usize> = levels.iter().enumerate().map(|(i, l)| (l.as_str(), i)).collect();
        let cc: Vec<usize> = clusters.iter().map(|c| pos[c.as_str()]).collect();
        adjust_by_clusters(toc, &cc, levels.len(), &n_umis, &rho_cells, &soup.est)
    } else {
        adjust_by_cells(toc, &n_umis, &rho_cells, &soup.est)
    };
    // the rounding, from set.seed(seed): nothing draws in between (M41)
    let mut rng = RRng::new(p.seed);
    let corrected = round_to_int(&adjusted.unrounded, &mut rng);
    Ok(Corrected {
        feature_lines: counts.feature_lines.clone(),
        barcodes: counts.barcodes.clone(),
        rownames,
        clusters,
        n_umis,
        soup,
        estimate,
        given_log,
        rho,
        adjusted,
        corrected,
        random_seed: rng.random_seed(),
        params: p.clone(),
    })
}
