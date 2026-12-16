//! The files of a run (docs/PLAN.md F3), as text built from [`Decontaminated`], in the layout of the R reference
//! script's (`validation/R/lib/decontx.R`, `dx_write_results`): doubles as `%.17g`, logicals as `TRUE`/`FALSE`.
//! The command writes them, and so does the in-memory test, so both routes give the same bytes.

use crate::em::Profile;
use crate::run::Decontaminated;
use scio::{fmt17, Json};
use std::io;
use std::path::Path;

pub const CONTAMINATION: &str = "contamination.tsv";
pub const PHI: &str = "phi.tsv.gz";
pub const ETA: &str = "eta.tsv.gz";
pub const LOGLIK: &str = "loglik.txt";
/// decontX's UMAP, with `--umap`.
pub const UMAP: &str = "umap.tsv";
/// The two 10x directories (decision F-2).
pub const UNROUNDED: &str = "decontaminated_unrounded";
pub const DECONTAMINATED: &str = "decontaminated";

/// One row per input cell, in input order: `barcode`, `contamination`, `decontX_clusters` (the renumbered
/// labels), `theta`, `dropped` (whether the rounding left the cell with no counts).
pub fn contamination_tsv(d: &Decontaminated) -> String {
    let mut s = String::with_capacity(d.n_cells() * 64);
    s.push_str("barcode\tcontamination\tdecontX_clusters\ttheta\tdropped\n");
    for j in 0..d.n_cells() {
        s.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\n",
            d.barcodes[j],
            fmt17(d.contamination[j]),
            d.z[j] + 1,
            fmt17(d.theta[j]),
            if d.dropped[j] { "TRUE" } else { "FALSE" }
        ));
    }
    s
}

/// `phi` or `eta`, G x K: `id`, `symbol` (the feature lines' first two fields), then the K columns.
pub fn profile_tsv(p: &Profile, feature_lines: &[String]) -> String {
    let mut s = String::with_capacity(p.nrow * (40 + 24 * p.k));
    s.push_str("id\tsymbol");
    for c in 1..=p.k {
        s.push_str(&format!("\t{c}"));
    }
    s.push('\n');
    for (r, line) in feature_lines.iter().enumerate() {
        let mut f = line.split('\t');
        s.push_str(f.next().unwrap_or(""));
        s.push('\t');
        s.push_str(f.next().unwrap_or(""));
        for c in 0..p.k {
            s.push('\t');
            s.push_str(&fmt17(p.x[c * p.nrow + r]));
        }
        s.push('\n');
    }
    s
}

/// The log-likelihoods, one per line.
pub fn loglik_txt(d: &Decontaminated) -> String {
    d.loglik.iter().map(|&v| format!("{}\n", fmt17(v))).collect()
}

/// `barcode`, `DecontX_UMAP_1`, `DecontX_UMAP_2`, one row per cell (as R's reference script writes it).
pub fn umap_tsv(d: &Decontaminated, u: &crate::umap::Umap) -> String {
    let n = d.n_cells();
    let mut s = String::from("barcode\tDecontX_UMAP_1\tDecontX_UMAP_2\n");
    for i in 0..n {
        s.push_str(&format!("{}\t{}\t{}\n", d.barcodes[i], fmt17(u.coords[i]), fmt17(u.coords[n + i])));
    }
    s
}

/// The tables' names and bytes.
pub fn tables(d: &Decontaminated) -> Vec<(&'static str, Vec<u8>)> {
    let mut t = vec![
        (CONTAMINATION, contamination_tsv(d).into_bytes()),
        (PHI, scio::deflate::gzip(profile_tsv(&d.phi, &d.feature_lines).as_bytes())),
        (ETA, scio::deflate::gzip(profile_tsv(&d.eta, &d.feature_lines).as_bytes())),
        (LOGLIK, loglik_txt(d).into_bytes()),
    ];
    if let Some(u) = &d.umap {
        t.push((UMAP, umap_tsv(d, u).into_bytes()));
    }
    t
}

/// What the two 10x directories hold.
pub struct Written {
    pub unrounded: scio::tenx::Written,
    pub decontaminated: scio::tenx::Written,
}

/// Writes [`tables`] and the two 10x directories into `dir`; returns the tables' SHA-256 and what the
/// directories hold.
pub fn write(d: &Decontaminated, dir: &Path, threads: usize) -> io::Result<(Vec<(&'static str, String)>, Written)> {
    let mut digests = Vec::new();
    for (name, bytes) in tables(d) {
        std::fs::write(dir.join(name), &bytes)?;
        digests.push((name, scio::sha256::hex(&bytes)));
    }
    let software = format!("scrust {} decontx", env!("CARGO_PKG_VERSION"));
    let unrounded = d.unrounded.write(&dir.join(UNROUNDED), &software, threads)?;
    let decontaminated = d.decontaminated.write(&dir.join(DECONTAMINATED), &software, threads)?;
    Ok((digests, Written { unrounded, decontaminated }))
}

/// R's digest of `.Random.seed`: SHA-256 of the integers joined by commas.
pub fn rng_digest(seed: &[i32]) -> String {
    let s: Vec<String> = seed.iter().map(|v| v.to_string()).collect();
    scio::sha256::hex(s.join(",").as_bytes())
}

/// The reference scripts' `raw_sha256`: SHA-256 of the doubles, little-endian, in order.
pub fn doubles_sha256(x: &[f64]) -> String {
    let mut b = Vec::with_capacity(x.len() * 8);
    for v in x {
        b.extend_from_slice(&v.to_le_bytes());
    }
    scio::sha256::hex(&b)
}

fn strs17(x: &[f64]) -> Json {
    Json::Vector(x.iter().map(|&v| Json::Str(fmt17(v))).collect())
}

/// `summary.json`'s `result`, with the R reference script's members (`dx_write_results`) where they mean the
/// same, then the port's own.
pub fn result_json(d: &Decontaminated, field_unrounded: &str, field_rounded: &str) -> Json {
    let u = &d.unrounded.matrix;
    let dropped: Vec<Json> = d.barcodes.iter().zip(&d.dropped).filter(|(_, &x)| x).map(|(b, _)| Json::Str(b.clone())).collect();
    let last = d.iterations.last();
    Json::obj(vec![
        ("n_cells", Json::Int(d.n_cells() as i64)),
        ("n_features", Json::Int(d.n_features() as i64)),
        ("K", Json::Int(d.k as i64)),
        ("z_given", Json::Bool(d.own.is_none())),
        ("iteration", Json::Int(d.iteration as i64)),
        ("delta", strs17(&d.delta)),
        ("n_loglik", Json::Int(d.loglik.len() as i64)),
        ("loglik_last", d.loglik.last().map(|&v| Json::Str(fmt17(v))).unwrap_or(Json::Null)),
        ("contamination_mean", Json::Str(fmt17(rcompat::summary::mean(&d.contamination, false)))),
        (
            "background",
            match &d.background {
                Some(b) => Json::obj(vec![("barcodes", Json::Int(b.barcodes() as i64)), ("total", Json::Str(fmt17(b.total)))]),
                None => Json::Null,
            },
        ),
        (
            "decontxcounts",
            Json::obj(vec![
                ("nnz", Json::Int(u.nnz() as i64)),
                ("input_nnz", Json::Int(u.nnz() as i64)),
                ("same_pattern_as_input", Json::Bool(true)),
                ("explicit_zeros", Json::Int(u.x.iter().filter(|&&v| v == 0.0).count() as i64)),
                ("field", Json::Str(field_unrounded.into())),
                ("x_sha256", Json::Str(doubles_sha256(&u.x))),
            ]),
        ),
        (
            "rounded",
            Json::obj(vec![
                ("n_cells", Json::Int(d.decontaminated.n_cells() as i64)),
                ("nnz", Json::Int(d.decontaminated.matrix.nnz() as i64)),
                ("field", Json::Str(field_rounded.into())),
                ("dropped", Json::Int(d.n_dropped() as i64)),
            ]),
        ),
        ("dropped_barcodes", Json::Vector(dropped)),
        (
            "run_params",
            Json::obj(vec![
                ("maxIter", Json::Int(d.params.max_iter as i64)),
                ("delta", Json::Vector(d.params.delta.iter().map(|&v| Json::Num(v)).collect())),
                ("estimateDelta", Json::Bool(d.params.estimate_delta)),
                ("convergence", Json::Num(d.params.convergence)),
                ("varGenes", Json::Int(d.params.var_genes as i64)),
                ("dbscanEps", Json::Num(d.params.dbscan_eps)),
            ]),
        ),
        (
            "rng",
            Json::obj(vec![
                ("seed", Json::Int(d.params.seed as i64)),
                ("before_sha256", Json::Str(rng_digest(&d.rng_before))),
                // with_seed restores R's stream on exit: after the call it is as before
                ("after_sha256", Json::Str(rng_digest(&d.rng_before))),
                ("after_is_set_seed", Json::Bool(true)),
                ("after_rbeta_sha256", Json::Str(rng_digest(&d.rng_after_rbeta))),
                ("after_em_sha256", Json::Str(rng_digest(&d.rng_after_em))),
            ]),
        ),
        // the port's own
        ("converged", Json::Bool(d.converged)),
        ("divergence_last", last.map(|i| Json::Str(fmt17(i.divergence))).unwrap_or(Json::Null)),
        ("loglik", strs17(&d.loglik)),
        ("fit_dirichlet_restarts", Json::Int(d.iterations.iter().filter(|i| i.fit_restarted == Some(true)).count() as i64)),
        ("fit_dirichlet_constants", Json::Int(d.iterations.iter().filter(|i| i.fit_constant.is_some()).count() as i64)),
        ("fit_dirichlet_steps", Json::Int(d.iterations.iter().filter_map(|i| i.fit_steps).map(|s| s as i64).sum())),
        ("background_barcodes_in_cells", d.background.as_ref().map(|b| Json::Int(b.barcodes_in_cells as i64)).unwrap_or(Json::Null)),
        ("cluster_sizes", Json::Vector(crate::em::members(&d.z, d.k).iter().map(|m| Json::Int(m.len() as i64)).collect())),
        ("own_clusters", d.own.as_ref().map(own_json).unwrap_or(Json::Null)),
    ])
}

/// decontX's own clustering (M38): each DBSCAN call (its `eps`, how many labels, how many noise points).
pub fn own_json(o: &crate::own::Own) -> Json {
    let calls = o
        .dbscan
        .iter()
        .map(|(eps, lab)| {
            let distinct: std::collections::BTreeSet<i32> = lab.iter().copied().collect();
            Json::obj(vec![("eps", Json::Str(fmt17(*eps))), ("labels", Json::Int(distinct.len() as i64)), ("noise", Json::Int(lab.iter().filter(|&&l| l == 0).count() as i64))])
        })
        .collect();
    Json::obj(vec![("method", Json::Str("dbscan".into())), ("dbscan", Json::Vector(calls))])
}
