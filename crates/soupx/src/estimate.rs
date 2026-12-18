//! `autoEstCont` (SoupX 1.6.2, `R/autoEstCont.R`), `estimateNonExpressingCells`
//! (`R/estimateNonExpressingCells.R`) and `setContaminationFraction` (`R/setProperties.R`), translated
//! statement by statement, and the workflow's fallback (`soupx.R`: `autoEstCont` again with
//! `forceAccept = TRUE` after any error; docs/PLAN.md G1 step 4).
//!
//! Messages and warnings are collected in the order R emits them; a `stop` is an `Err` with R's text.

use nmath::arith::{r_pow, seq_by};
use nmath::gammadist::{dgamma, ppois, qgamma};
use nmath::order::order;
use nmath::padjust::p_adjust_bh;
use nmath::quantile::quantile7;
use nmath::summary::mean;
use nmath::which::which_max;
use rcollate::Collator;
use scio::sparse::CscMatrix;

use crate::markers::{best_markers, quick_markers, rank_by_order, Marker, QuickMarkers};
use crate::profile::{cell_totals, SoupProfile};

/// `autoEstCont`'s parameters (its defaults: [`Params::default`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Params {
    pub tfidf_min: f64,
    pub soup_quantile: f64,
    pub max_markers: usize,
    pub contamination_range: (f64, f64),
    pub rho_max_fdr: f64,
    pub prior_rho: f64,
    pub prior_rho_std_dev: f64,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            tfidf_min: 1.0,
            soup_quantile: 0.90,
            max_markers: 100,
            contamination_range: (0.01, 0.8),
            rho_max_fdr: 0.2,
            prior_rho: 0.05,
            prior_rho_std_dev: 0.10,
        }
    }
}

/// `estimateNonExpressingCells`' intermediates (markers × cells, column-major unless noted).
#[derive(Debug, Clone)]
pub struct NonExpressing {
    /// The markers' rows in `toc`.
    pub rows: Vec<usize>,
    pub cnts: Vec<f64>,
    pub exp: Vec<f64>,
    /// `ppois(cnts - 1, exp, lower.tail = FALSE)`.
    pub p_ppois: Vec<f64>,
    /// After BH by marker, across the cells.
    pub p_bh: Vec<f64>,
    /// Clusters × markers: each cluster's minimum.
    pub clust_min: Vec<f64>,
    /// Clusters × markers: `clust_min >= FDR`.
    pub flags: Vec<bool>,
    /// The cells (rows) flagged, summed over the markers: `sum(clustExp)` of the expanded matrix.
    pub flagged_cells: usize,
}

/// One row of `fit$dd`.
#[derive(Debug, Clone, PartialEq)]
pub struct Estimate {
    pub gene: String,
    pub pass_non_exp: bool,
    pub rho_est: f64,
    pub rho_idx: f64,
    pub obs_cnt: f64,
    pub exp_cnt: f64,
    pub is_expressed_fdr: f64,
    pub gene_idx: Option<usize>,
    pub tfidf: f64,
    pub soup_idx: Option<usize>,
    pub soup_exp: f64,
    pub use_est: bool,
    pub rho_high: f64,
    pub rho_low: f64,
}

/// `autoEstCont`'s result: `sc$fit` and what it was made from.
#[derive(Debug, Clone)]
pub struct Fit {
    /// The clusters, in `split`'s order (R's collation).
    pub clusters: Vec<String>,
    /// Each cell's cluster, as a position in `clusters`.
    pub cell_cluster: Vec<usize>,
    /// The cells' totals (`nUMIs`).
    pub n_umis: Vec<f64>,
    /// The cluster sums (`ssc$toc`), features × clusters, column-major.
    pub cluster_toc: Vec<f64>,
    /// The clusters' totals.
    pub cluster_umis: Vec<f64>,
    /// `order(soupProfile$est, decreasing = TRUE)`.
    pub soup_order: Vec<usize>,
    pub soup_min: f64,
    pub quick: QuickMarkers,
    /// `fit$markersUsed`: the markers after the tf-idf cut.
    pub markers: Vec<Marker>,
    /// `nrow(filtPass)`.
    pub filt_pass: usize,
    /// The markers used (`tgts`), in order.
    pub targets: Vec<String>,
    pub non_expressing: NonExpressing,
    /// Markers × clusters, column-major: `ute`, `expCnts`, `obsCnts`, `pp`, `qq`, `rhos`, `rhoIdx`.
    pub ute: Vec<bool>,
    pub exp_cnts: Vec<f64>,
    pub obs_cnts: Vec<f64>,
    pub pp: Vec<f64>,
    pub qq: Vec<f64>,
    /// `fit$dd`.
    pub dd: Vec<Estimate>,
    pub k: f64,
    pub theta: f64,
    /// `seq(0, 1, .001)`.
    pub rho_probes: Vec<f64>,
    /// `fit$posterior`.
    pub posterior: Vec<f64>,
    /// The prior's density at the probes (the plot's dashed line).
    pub prior: Vec<f64>,
    /// The probes within `contaminationRange` (0-based).
    pub window: Vec<usize>,
    pub rho_est: f64,
    pub rho_fwhm: (f64, f64),
}

/// What `autoEstCont` printed, in order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Log {
    pub messages: Vec<String>,
    pub warnings: Vec<String>,
}

/// The estimate the workflow ends with.
#[derive(Debug, Clone)]
pub struct Contamination {
    pub fit: Fit,
    /// `rho`, the contamination fraction set for every cell.
    pub rho: f64,
    /// The first attempt's error, when the fallback ran.
    pub first_error: Option<String>,
    pub log: Log,
}

/// R's `min` of doubles: NaN propagates.
fn r_min(x: impl Iterator<Item = f64>) -> f64 {
    let mut s = f64::INFINITY;
    let mut nan = false;
    for v in x {
        if v.is_nan() {
            nan = true;
        } else if v < s {
            s = v;
        }
    }
    if nan {
        f64::NAN
    } else {
        s
    }
}

/// R's `max` of doubles: NaN propagates.
fn r_max(x: impl Iterator<Item = f64>) -> f64 {
    let mut s = f64::NEG_INFINITY;
    let mut nan = false;
    for v in x {
        if v.is_nan() {
            nan = true;
        } else if v > s {
            s = v;
        }
    }
    if nan {
        f64::NAN
    } else {
        s
    }
}

/// `sprintf("%.2f", x)`.
fn f2(x: f64) -> String {
    format!("{x:.2}")
}

/// `sprintf("%.2g", x)`.
fn g2(x: f64) -> String {
    scio::text::fmt_g(x, 2)
}

/// `autoEstCont(sc, forceAccept = force_accept)` with the other arguments in `p`, on `toc` (features ×
/// cells, row names `rownames`), each cell's cluster, and the soup profile; `Err` is R's `stop`.
#[allow(clippy::too_many_arguments)]
pub fn auto_est_cont(
    toc: &CscMatrix,
    rownames: &[String],
    clusters: &[String],
    soup: &SoupProfile,
    p: &Params,
    force_accept: bool,
    coll: &Collator,
    log: &mut Log,
) -> Result<(Fit, f64), String> {
    let g = toc.nrow;
    let ncell = toc.ncol;
    if clusters.len() != ncell || rownames.len() != g || soup.est.len() != g {
        return Err("autoEstCont: the clusters, row names or soup profile do not match the counts".into());
    }
    // s = split(rownames(sc$metaData), sc$metaData$clusters)
    let levels = coll.factor_levels(clusters);
    let kk = levels.len();
    let pos: std::collections::HashMap<&str, usize> = levels.iter().enumerate().map(|(i, l)| (l.as_str(), i)).collect();
    let cell_cluster: Vec<usize> = clusters.iter().map(|c| pos[c.as_str()]).collect();
    // tmp = do.call(cbind, lapply(s, function(e) rowSums(sc$toc[, e, drop = FALSE])))
    let mut cluster_toc = vec![0.0; g * kk];
    for j in 0..ncell {
        let k = cell_cluster[j];
        let (rows, xs) = toc.col(j);
        for (&i, &x) in rows.iter().zip(xs) {
            cluster_toc[k * g + i as usize] += x;
        }
    }
    let n_umis = cell_totals(toc);
    let cluster_umis: Vec<f64> = (0..kk)
        .map(|k| {
            let mut s = nmath::ldouble::F80::ZERO;
            for i in 0..g {
                s = s.add_f64(cluster_toc[k * g + i]);
            }
            s.to_f64()
        })
        .collect();

    // the soup's top genes
    let soup_order = order(&soup.est, true);
    let soup_min = quantile7(&soup.est, &[p.soup_quantile])[0];
    // the markers
    let quick = quick_markers(toc, rownames, clusters, coll, None, 0.01, 0.9)?;
    let markers = best_markers(&quick.table, coll, p.tfidf_min);
    let row_of: std::collections::HashMap<&str, usize> = rownames.iter().enumerate().map(|(i, r)| (r.as_str(), i)).collect();
    let in_soup: std::collections::HashSet<&str> =
        soup_order.iter().filter(|&&i| soup.est[i] > soup_min).map(|&i| rownames[i].as_str()).collect();
    let filt: Vec<&Marker> = markers.iter().filter(|m| in_soup.contains(m.gene.as_str())).collect();
    let targets: Vec<String> = filt.iter().take(p.max_markers).map(|m| m.gene.clone()).collect();
    let filt_pass = filt.len();
    drop(filt);
    log.messages.push(format!(
        "{} genes passed tf-idf cut-off and {} soup quantile filter.  Taking the top {}.\n",
        markers.len(),
        filt_pass,
        targets.len()
    ));
    if targets.is_empty() {
        return Err("No plausible marker genes found.  Is the channel low complexity (see help)?  If not, reduce tfidfMin or soupQuantile".into());
    }
    if targets.len() < 10 {
        log.warnings.push("Fewer than 10 marker genes found.  Is this channel low complexity (see help)?  If not, consider reducing tfidfMin or soupQuantile".into());
    }
    let nt = targets.len();
    let rows: Vec<usize> = targets.iter().map(|t| row_of[t.as_str()]).collect();

    // estimateNonExpressingCells(sc, tmp, maximumContamination = max(contaminationRange), FDR = rhoMaxFDR)
    let max_cont = p.contamination_range.1;
    let mut cnts = vec![0.0; nt * ncell];
    let tpos: std::collections::HashMap<usize, usize> = rows.iter().enumerate().map(|(t, &r)| (r, t)).collect();
    for j in 0..ncell {
        let (rs, xs) = toc.col(j);
        for (&i, &x) in rs.iter().zip(xs) {
            if let Some(&t) = tpos.get(&(i as usize)) {
                cnts[j * nt + t] = x;
            }
        }
    }
    let scaled: Vec<f64> = n_umis.iter().map(|&n| n * max_cont).collect();
    let mut exp = vec![0.0; nt * ncell];
    let mut p_ppois = vec![0.0; nt * ncell];
    for j in 0..ncell {
        for t in 0..nt {
            let e = soup.est[rows[t]] * scaled[j];
            exp[j * nt + t] = e;
            p_ppois[j * nt + t] = ppois(cnts[j * nt + t] - 1.0, e, false, false);
        }
    }
    let mut p_bh = vec![0.0; nt * ncell];
    for t in 0..nt {
        let r: Vec<f64> = (0..ncell).map(|j| p_ppois[j * nt + t]).collect();
        for (j, v) in p_adjust_bh(&r).into_iter().enumerate() {
            p_bh[j * nt + t] = v;
        }
    }
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); kk];
    for (j, &k) in cell_cluster.iter().enumerate() {
        members[k].push(j);
    }
    let mut clust_min = vec![0.0; kk * nt];
    let mut flags = vec![false; kk * nt];
    for t in 0..nt {
        for k in 0..kk {
            let m = r_min(members[k].iter().map(|&j| p_bh[j * nt + t]));
            clust_min[t * kk + k] = m;
            flags[t * kk + k] = m >= p.rho_max_fdr;
        }
    }
    let flagged_cells: usize = (0..ncell).map(|j| (0..nt).filter(|&t| flags[t * kk + cell_cluster[j]]).count()).sum();
    if flagged_cells == 0 {
        log.warnings.push("No non-expressing cells identified.  Consider setting clusters=FALSE, increasing maximumContamination and/or FDR".into());
    }
    if flagged_cells > 0 && flagged_cells < 100 {
        log.warnings.push("Fewer than 100 non-expressing cells identified.  The estimation of the contamination fraction may be inaccurate.  Consider setting clusters=FALSE, increasing maximumContamination and/or FDR".into());
    }
    let non_expressing = NonExpressing { rows: rows.clone(), cnts, exp, p_ppois, p_bh, clust_min, flags: flags.clone(), flagged_cells };

    // the estimates, markers × clusters (column-major)
    let mut ute = vec![false; nt * kk];
    let mut exp_cnts = vec![0.0; nt * kk];
    let mut obs_cnts = vec![0.0; nt * kk];
    let mut pp = vec![0.0; nt * kk];
    for k in 0..kk {
        for t in 0..nt {
            let i = k * nt + t;
            ute[i] = flags[t * kk + k];
            exp_cnts[i] = soup.est[rows[t]] * cluster_umis[k];
            obs_cnts[i] = cluster_toc[k * g + rows[t]];
            pp[i] = ppois(obs_cnts[i], exp_cnts[i] * max_cont, true, false);
        }
    }
    let qq = p_adjust_bh(&pp);
    let rhos: Vec<f64> = obs_cnts.iter().zip(&exp_cnts).map(|(o, e)| o / e).collect();
    let mut rho_idx = vec![0.0; nt * kk];
    for t in 0..nt {
        let r: Vec<f64> = (0..kk).map(|k| rhos[k * nt + t]).collect();
        for (k, v) in rank_by_order(&r).into_iter().enumerate() {
            rho_idx[k * nt + t] = v;
        }
    }
    let mut soup_rank = vec![0usize; g];
    for (r, &i) in soup_order.iter().enumerate() {
        soup_rank[i] = r;
    }
    let alpha = (1.0 - 0.95) / 2.0;
    let mut dd = Vec::with_capacity(nt * kk);
    for k in 0..kk {
        for t in 0..nt {
            let i = k * nt + t;
            let gene = targets[t].clone();
            let gene_idx = markers.iter().position(|m| m.gene == gene);
            let x = obs_cnts[i];
            let e = exp_cnts[i];
            dd.push(Estimate {
                gene,
                pass_non_exp: ute[i],
                rho_est: rhos[i],
                rho_idx: rho_idx[i],
                obs_cnt: x,
                exp_cnt: e,
                is_expressed_fdr: qq[i],
                gene_idx,
                tfidf: gene_idx.map(|m| markers[m].tfidf).unwrap_or(f64::NAN),
                soup_idx: Some(soup_rank[rows[t]]),
                soup_exp: soup.est[rows[t]],
                use_est: ute[i],
                rho_high: qgamma(1.0 - alpha, x + 1.0, 1.0, true, false) / e,
                rho_low: (if x == 0.0 { 0.0 } else { qgamma(alpha, x, 1.0, true, false) }) / e,
            });
        }
    }
    let n_use = dd.iter().filter(|d| d.use_est).count();
    if n_use < 10 {
        log.warnings.push("Fewer than 10 independent estimates, rho estimation is likely to be unstable.  Consider reducing tfidfMin or increasing SoupMin.".into());
    }
    log.messages.push(format!("Using {n_use} independent estimates of rho.\n"));

    // the posterior
    let rho_probes = seq_by(0.0, 1.0, 0.001).map_err(|e| e.to_string())?;
    let v2 = r_pow(p.prior_rho_std_dev / p.prior_rho, 2.0);
    let k = 1.0 + r_pow(v2, -2.0) / 2.0 * (1.0 + (1.0 + 4.0 * v2).sqrt());
    let theta = p.prior_rho / (k - 1.0);
    let used: Vec<&Estimate> = dd.iter().filter(|d| d.use_est).collect();
    let mut dens = vec![0.0; used.len()];
    let posterior: Vec<f64> = rho_probes
        .iter()
        .map(|&e| {
            for (d, u) in dens.iter_mut().zip(&used) {
                *d = dgamma(e, k + u.obs_cnt, theta / (1.0 + theta * u.exp_cnt), false);
            }
            mean(&dens, false)
        })
        .collect();
    let prior: Vec<f64> = rho_probes.iter().map(|&e| dgamma(e, k, theta, false)).collect();
    let (lo, hi) = p.contamination_range;
    let window: Vec<usize> = (0..rho_probes.len()).filter(|&i| rho_probes[i] >= lo && rho_probes[i] <= hi).collect();
    let wv: Vec<f64> = window.iter().map(|&i| posterior[i]).collect();
    let best = which_max(&wv).ok_or_else(|| "autoEstCont: no posterior within contaminationRange".to_string())?;
    let rho_est = rho_probes[window[best]];
    let half = r_max(wv.iter().copied()) / 2.0;
    let near: Vec<f64> = window.iter().filter(|&&i| posterior[i] >= half).map(|&i| rho_probes[i]).collect();
    let rho_fwhm = (r_min(near.iter().copied()), r_max(near.iter().copied()));
    log.messages.push(format!("Estimated global rho of {}\n", f2(rho_est)));

    let fit = Fit {
        clusters: levels,
        cell_cluster,
        n_umis,
        cluster_toc,
        cluster_umis,
        soup_order,
        soup_min,
        quick,
        markers,
        filt_pass,
        targets,
        non_expressing,
        ute,
        exp_cnts,
        obs_cnts,
        pp,
        qq,
        dd,
        k,
        theta,
        rho_probes,
        posterior,
        prior,
        window,
        rho_est,
        rho_fwhm,
    };
    let rho = set_contamination_fraction(rho_est, force_accept, log)?;
    Ok((fit, rho))
}

/// `setContaminationFraction(sc, contFrac, forceAccept)` for one fraction: its checks (a stop above 1
/// whatever `forceAccept`; above 0.5 a stop, or a message with `forceAccept`; above 0.3 a warning, or a
/// message), then the fraction set for every cell.
pub fn set_contamination_fraction(cont_frac: f64, force_accept: bool, log: &mut Log) -> Result<f64, String> {
    if cont_frac > 1.0 {
        return Err("Contamination fraction greater than 1 detected.  This is impossible and likely represents a failure in the estimation procedure used.".into());
    }
    if cont_frac > 0.5 {
        let m = format!(
            "Extremely high contamination estimated ({}).  This likely represents a failure in estimating the contamination fraction.  Set forceAccept=TRUE to proceed with this value.",
            g2(cont_frac)
        );
        if force_accept {
            log.messages.push(m + "\n");
        } else {
            return Err(m);
        }
    } else if cont_frac > 0.3 {
        let m = format!("Estimated contamination is very high ({}).", g2(cont_frac));
        if force_accept {
            log.messages.push(m + "\n");
        } else {
            log.warnings.push(m);
        }
    }
    Ok(cont_frac)
}

/// The workflow's call (`soupx.R`): `autoEstCont(sc)`, and after any error `autoEstCont(sc, forceAccept =
/// TRUE)`, with the script's message between.
pub fn estimate_contamination(
    toc: &CscMatrix,
    rownames: &[String],
    clusters: &[String],
    soup: &SoupProfile,
    p: &Params,
    coll: &Collator,
) -> Result<Contamination, String> {
    let mut log = Log::default();
    match auto_est_cont(toc, rownames, clusters, soup, p, false, coll, &mut log) {
        Ok((fit, rho)) => Ok(Contamination { fit, rho, first_error: None, log }),
        Err(e) => {
            log.messages.push(format!("autoEstCont failed ({e}); retrying with forceAccept = TRUE.\n"));
            let (fit, rho) = auto_est_cont(toc, rownames, clusters, soup, p, true, coll, &mut log)?;
            Ok(Contamination { fit, rho, first_error: Some(e), log })
        }
    }
}
