//! `quickMarkers` (SoupX 1.6.2, `R/quickMarkers.R`) and `autoEstCont`'s marker filter (`R/autoEstCont.R`;
//! docs/PLAN.md G1 step 4), translated statement by statement.
//!
//! `quickMarkers(toc, clusters, N, FDR = 0.01, expressCut = 0.9)`:
//! - the entries above `expressCut` counted per gene and cluster: `split(factor(rownames(toc))[i], clusters[j])`
//!   then `table`, so the genes are `factor`'s levels (R's collation, [`rcollate`]) and the clusters
//!   `split`'s (the clusters with such an entry, in collation order);
//! - `tf = nObs / clCnts`, `ntf = (nTot - nObs) / (ncol(toc) - clCnts)`, `idf = log(ncol(toc) / nTot)`,
//!   `score = tf * idf`;
//! - per cluster, `p.adjust(phyper(nObs - 1, nTot, ncol(toc) - nTot, clCnts, lower.tail = FALSE), "BH")`;
//! - the second-best cluster's frequency (`max` of the others) and name (`which.max`);
//! - per cluster, the genes by decreasing score (`order`, NaN last), the first `N` if at least `N` have
//!   `qval < FDR`, else those that do; `autoEstCont` passes `N = Inf`.

use std::cmp::Ordering;

use nmath::hyper::phyper;
use nmath::libm::log;
use nmath::order::{order, order_int};
use nmath::padjust::p_adjust_bh;
use nmath::which::which_max;
use rcollate::Collator;
use scio::sparse::CscMatrix;

/// One row of `quickMarkers`' table.
#[derive(Debug, Clone, PartialEq)]
pub struct Marker {
    pub gene: String,
    pub cluster: String,
    pub gene_frequency: f64,
    pub gene_frequency_outside_cluster: f64,
    pub gene_frequency_second_best: f64,
    pub gene_frequency_global: f64,
    pub second_best_cluster_name: String,
    pub tfidf: f64,
    pub idf: f64,
    pub qval: f64,
}

/// `quickMarkers`' intermediate tables (G genes in level order × K' clusters, column-major) and its table.
#[derive(Debug, Clone)]
pub struct QuickMarkers {
    /// `rownames(nObs)`: the genes, in `factor`'s level order.
    pub genes: Vec<String>,
    /// `colnames(nObs)`: the clusters with an entry above `expressCut`, in `split`'s order.
    pub clusters: Vec<String>,
    /// `clCnts[colnames(nObs)]`: each cluster's cells.
    pub cl_counts: Vec<f64>,
    pub n_obs: Vec<f64>,
    pub n_tot: Vec<f64>,
    pub tf: Vec<f64>,
    pub ntf: Vec<f64>,
    pub idf: Vec<f64>,
    pub score: Vec<f64>,
    pub qvals: Vec<f64>,
    pub snd_best: Vec<f64>,
    pub snd_best_name: Vec<String>,
    pub table: Vec<Marker>,
}

/// `factor`'s or `split`'s levels: the unique values in R's collation order.
fn levels(coll: &Collator, x: &[String]) -> Vec<String> {
    coll.factor_levels(x)
}

/// `quickMarkers(toc, clusters, N, FDR, expressCut)`. `rownames` are `toc`'s row names (Read10X's: the
/// features' symbols made unique), `clusters` each cell's cluster (as character); `n = None` is `N = Inf`.
pub fn quick_markers(
    toc: &CscMatrix,
    rownames: &[String],
    clusters: &[String],
    coll: &Collator,
    n: Option<usize>,
    fdr: f64,
    express_cut: f64,
) -> Result<QuickMarkers, String> {
    let ncol = toc.ncol;
    if clusters.len() != ncol || rownames.len() != toc.nrow {
        return Err("quickMarkers: clusters or row names do not match the counts".into());
    }
    // clCnts = table(clusters): every cluster, in level order
    let all_levels = levels(coll, clusters);
    let mut cl_cnts_all = vec![0.0; all_levels.len()];
    let level_of = |lv: &[String], s: &str| lv.iter().position(|v| v == s).unwrap();
    let cell_cluster: Vec<usize> = clusters.iter().map(|c| level_of(&all_levels, c)).collect();
    for &k in &cell_cluster {
        cl_cnts_all[k] += 1.0;
    }
    // the genes: factor(rownames(toc))'s levels
    let genes = levels(coll, rownames);
    let mut gene_level = vec![0usize; toc.nrow];
    {
        let pos: std::collections::HashMap<&str, usize> = genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
        for (r, name) in rownames.iter().enumerate() {
            gene_level[r] = pos[name.as_str()];
        }
    }
    let g = genes.len();
    // nObs, by every cluster first; split() keeps the clusters with at least one entry
    let mut counts_all = vec![0.0; g * all_levels.len()];
    let mut present = vec![false; all_levels.len()];
    for j in 0..ncol {
        let (rows, xs) = toc.col(j);
        let k = cell_cluster[j];
        for (&i, &x) in rows.iter().zip(xs) {
            if x > express_cut {
                counts_all[k * g + gene_level[i as usize]] += 1.0;
                present[k] = true;
            }
        }
    }
    let kept: Vec<usize> = (0..all_levels.len()).filter(|&k| present[k]).collect();
    let kk = kept.len();
    let out_clusters: Vec<String> = kept.iter().map(|&k| all_levels[k].clone()).collect();
    let cl_counts: Vec<f64> = kept.iter().map(|&k| cl_cnts_all[k]).collect();
    let mut n_obs = vec![0.0; g * kk];
    for (c, &k) in kept.iter().enumerate() {
        n_obs[c * g..(c + 1) * g].copy_from_slice(&counts_all[k * g..(k + 1) * g]);
    }
    drop(counts_all);
    // nTot = rowSums(nObs)
    let mut n_tot = vec![0.0; g];
    for c in 0..kk {
        for i in 0..g {
            n_tot[i] += n_obs[c * g + i];
        }
    }
    let ncol_f = ncol as f64;
    let mut tf = vec![0.0; g * kk];
    let mut ntf = vec![0.0; g * kk];
    for c in 0..kk {
        for i in 0..g {
            tf[c * g + i] = n_obs[c * g + i] / cl_counts[c];
            ntf[c * g + i] = (n_tot[i] - n_obs[c * g + i]) / (ncol_f - cl_counts[c]);
        }
    }
    let idf: Vec<f64> = n_tot.iter().map(|&t| log(ncol_f / t)).collect();
    let mut score = vec![0.0; g * kk];
    for c in 0..kk {
        for i in 0..g {
            score[c * g + i] = tf[c * g + i] * idf[i];
        }
    }
    let mut qvals = vec![0.0; g * kk];
    for c in 0..kk {
        let p: Vec<f64> = (0..g).map(|i| phyper(n_obs[c * g + i] - 1.0, n_tot[i], ncol_f - n_tot[i], cl_counts[c], false, false)).collect();
        qvals[c * g..(c + 1) * g].copy_from_slice(&p_adjust_bh(&p));
    }
    if kk < 2 {
        return Err("quickMarkers: fewer than two clusters with expressed genes (R's second-best cluster is undefined)".into());
    }
    // the second best: max and which.max over the other clusters, in column order
    let mut snd_best = vec![0.0; g * kk];
    let mut snd_best_name = vec![String::new(); g * kk];
    let mut others = Vec::with_capacity(kk - 1);
    for e in 0..kk {
        for i in 0..g {
            others.clear();
            others.extend((0..kk).filter(|&c| c != e).map(|c| tf[c * g + i]));
            snd_best[e * g + i] = r_max(&others);
            let w = which_max(&others).expect("which.max of tf");
            let c = (0..kk).filter(|&c| c != e).nth(w).unwrap();
            snd_best_name[e * g + i] = out_clusters[c].clone();
        }
    }
    // the table
    let mut table = Vec::new();
    for e in 0..kk {
        let col_score = &score[e * g..(e + 1) * g];
        let o = order(col_score, true);
        let picked: Vec<usize> = match n {
            Some(nn) if (0..g).filter(|&i| qvals[e * g + i] < fdr).count() >= nn => o[..nn.min(g)].to_vec(),
            _ => o.into_iter().filter(|&i| qvals[e * g + i] < fdr).collect(),
        };
        for i in picked {
            table.push(Marker {
                gene: genes[i].clone(),
                cluster: out_clusters[e].clone(),
                gene_frequency: tf[e * g + i],
                gene_frequency_outside_cluster: ntf[e * g + i],
                gene_frequency_second_best: snd_best[e * g + i],
                gene_frequency_global: n_tot[i] / ncol_f,
                second_best_cluster_name: snd_best_name[e * g + i].clone(),
                tfidf: score[e * g + i],
                idf: idf[i],
                qval: qvals[e * g + i],
            });
        }
    }
    Ok(QuickMarkers { genes, clusters: out_clusters, cl_counts, n_obs, n_tot, tf, ntf, idf, score, qvals, snd_best, snd_best_name, table })
}

/// R's `max` of doubles (`rmax` in `summary.c`): NaN propagates (NA before NaN is not distinguished here:
/// the frequencies hold neither); `-Inf` for none.
fn r_max(x: &[f64]) -> f64 {
    let mut s = f64::NEG_INFINITY;
    let mut nan = false;
    for &v in x {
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

/// R's comparison of two doubles as `order()` makes it (`rcmp`, `nalast = TRUE`): NaN last.
fn rcmp(x: f64, y: f64) -> Ordering {
    match (x.is_nan(), y.is_nan()) {
        (true, true) => Ordering::Equal,
        (true, false) => Ordering::Greater,
        (false, true) => Ordering::Less,
        _ => x.partial_cmp(&y).unwrap(),
    }
}

/// `autoEstCont`'s markers from `quickMarkers(N = Inf)`'s table:
/// `mrks[order(mrks$gene, -mrks$tfidf), ]`, `mrks[!duplicated(mrks$gene), ]`, `mrks[order(-mrks$tfidf), ]`,
/// `mrks[mrks$tfidf > tfidfMin, ]`. `order` with a character key compares by R's collation, then by the
/// numeric key, then by position (`listgreater`).
pub fn best_markers(table: &[Marker], coll: &Collator, tfidf_min: f64) -> Vec<Marker> {
    let mut idx: Vec<usize> = (0..table.len()).collect();
    idx.sort_by(|&a, &b| {
        coll.compare(&table[a].gene, &table[b].gene)
            .then_with(|| rcmp(-table[a].tfidf, -table[b].tfidf))
            .then(a.cmp(&b))
    });
    let mut seen = std::collections::HashSet::new();
    let dedup: Vec<&Marker> = idx.iter().map(|&i| &table[i]).filter(|m| seen.insert(m.gene.clone())).collect();
    let neg: Vec<f64> = dedup.iter().map(|m| -m.tfidf).collect();
    order(&neg, false).into_iter().map(|i| dedup[i]).filter(|m| m.tfidf > tfidf_min).cloned().collect()
}

/// `order(order(x))`: each value's rank, ties by position (1-based, as R's).
pub fn rank_by_order(x: &[f64]) -> Vec<f64> {
    let o = order(x, false);
    let oi: Vec<i32> = o.iter().map(|&i| i as i32).collect();
    order_int(&oi, false).into_iter().map(|r| (r + 1) as f64).collect()
}
