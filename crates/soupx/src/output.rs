//! The files of `scrust-soupx` (docs/PLAN.md G3; milestone M44), from [`Corrected`]: the tables as the reference
//! script writes them (`validation/R/lib/soupx.R`, `sx_write_results`: doubles as `%.17g`, logicals `TRUE` and
//! `FALSE`, R's `NA`), so that they equal R's direct runs byte for byte, and the two 10x directories.

use std::io;
use std::path::Path;

use nmath::summary::NA_REAL;
use scio::counts::Counts;
use scio::text::fmt17;

use crate::run::Corrected;

pub const SOUP_PROFILE: &str = "soup_profile.tsv";
pub const MARKERS: &str = "markers.tsv";
pub const ESTIMATES: &str = "estimates.tsv";
pub const POSTERIOR: &str = "posterior.tsv";
pub const METADATA: &str = "metadata.tsv";
pub const CORRECTED: &str = "corrected";
pub const UNROUNDED: &str = "corrected_unrounded";

fn tf(b: bool) -> &'static str {
    if b {
        "TRUE"
    } else {
        "FALSE"
    }
}

fn lines(head: &str, rows: impl Iterator<Item = String>) -> String {
    let mut s = String::from(head);
    s.push('\n');
    for r in rows {
        s.push_str(&r);
        s.push('\n');
    }
    s
}

/// `soup_profile.tsv`: id, symbol, est, counts.
pub fn soup_profile_tsv(c: &Corrected) -> String {
    lines(
        "id\tsymbol\test\tcounts",
        c.feature_lines.iter().enumerate().map(|(i, l)| {
            let mut f = l.split('\t');
            let (id, sym) = (f.next().unwrap_or(""), f.next().unwrap_or(""));
            format!("{id}\t{sym}\t{}\t{}", fmt17(c.soup.est[i]), fmt17(c.soup.counts[i]))
        }),
    )
}

/// `markers.tsv`: `fit$markersUsed`.
pub fn markers_tsv(c: &Corrected) -> Option<String> {
    let fit = &c.estimate.as_ref()?.fit;
    Some(lines(
        "gene\tcluster\tgeneFrequency\tgeneFrequencyOutsideCluster\tgeneFrequencySecondBest\tgeneFrequencyGlobal\tsecondBestClusterName\ttfidf\tidf\tqval",
        fit.markers.iter().map(|m| {
            format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                m.gene,
                m.cluster,
                fmt17(m.gene_frequency),
                fmt17(m.gene_frequency_outside_cluster),
                fmt17(m.gene_frequency_second_best),
                fmt17(m.gene_frequency_global),
                m.second_best_cluster_name,
                fmt17(m.tfidf),
                fmt17(m.idf),
                fmt17(m.qval)
            )
        }),
    ))
}

/// `estimates.tsv`: `fit$dd`.
pub fn estimates_tsv(c: &Corrected) -> Option<String> {
    let fit = &c.estimate.as_ref()?.fit;
    let int = |v: Option<usize>| v.map(|i| (i + 1).to_string()).unwrap_or_else(|| "NA".into());
    Some(lines(
        "gene\tpassNonExp\trhoEst\trhoIdx\tobsCnt\texpCnt\tisExpressedFDR\tgeneIdx\ttfidf\tsoupIdx\tsoupExp\tuseEst\trhoHigh\trhoLow",
        fit.dd.iter().map(|e| {
            format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                e.gene,
                tf(e.pass_non_exp),
                fmt17(e.rho_est),
                e.rho_idx as i64,
                fmt17(e.obs_cnt),
                fmt17(e.exp_cnt),
                fmt17(e.is_expressed_fdr),
                int(e.gene_idx),
                fmt17(if e.gene_idx.is_some() { e.tfidf } else { NA_REAL }),
                int(e.soup_idx),
                fmt17(e.soup_exp),
                tf(e.use_est),
                fmt17(e.rho_high),
                fmt17(e.rho_low)
            )
        }),
    ))
}

/// `posterior.tsv`: rho (the grid), posterior, prior.
pub fn posterior_tsv(c: &Corrected) -> Option<String> {
    let fit = &c.estimate.as_ref()?.fit;
    Some(lines(
        "rho\tposterior\tprior",
        (0..fit.rho_probes.len()).map(|i| format!("{}\t{}\t{}", fmt17(fit.rho_probes[i]), fmt17(fit.posterior[i]), fmt17(fit.prior[i]))),
    ))
}

/// `metadata.tsv`: barcode, nUMIs, clusters, rho.
pub fn metadata_tsv(c: &Corrected) -> String {
    lines(
        "barcode\tnUMIs\tclusters\trho",
        (0..c.barcodes.len()).map(|j| format!("{}\t{}\t{}\t{}", c.barcodes[j], fmt17(c.n_umis[j]), c.clusters[j], fmt17(c.rho))),
    )
}

/// The tables, by file name.
pub fn tables(c: &Corrected) -> Vec<(&'static str, String)> {
    let mut t = vec![(SOUP_PROFILE, soup_profile_tsv(c))];
    for (name, v) in [(MARKERS, markers_tsv(c)), (ESTIMATES, estimates_tsv(c)), (POSTERIOR, posterior_tsv(c))] {
        if let Some(v) = v {
            t.push((name, v));
        }
    }
    t.push((METADATA, metadata_tsv(c)));
    t
}

/// What the two 10x directories hold.
pub struct Written {
    pub unrounded: scio::tenx::Written,
    pub corrected: scio::tenx::Written,
}

/// Writes [`tables`] and the two 10x directories into `dir`; returns the tables' SHA-256 and what the
/// directories hold.
pub fn write(c: &Corrected, dir: &Path, software: &str, threads: usize) -> io::Result<(Vec<(&'static str, String)>, Written)> {
    let mut digests = Vec::new();
    for (name, text) in tables(c) {
        std::fs::write(dir.join(name), text.as_bytes())?;
        digests.push((name, scio::sha256::hex(text.as_bytes())));
    }
    let as_counts = |m: &scio::sparse::CscMatrix| Counts::new(m.clone(), c.barcodes.clone(), c.feature_lines.clone());
    let unrounded = as_counts(&c.adjusted.unrounded)?.write(&dir.join(UNROUNDED), software, threads)?;
    let corrected = as_counts(&c.corrected)?.write(&dir.join(CORRECTED), software, threads)?;
    Ok((digests, Written { unrounded, corrected }))
}
