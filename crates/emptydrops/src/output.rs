//! The files of a run (docs/PLAN.md E3), as text built from [`Called`], in the layout of the R reference
//! script's (`validation/R/lib/emptydrops.R`, `ed_write_results`): doubles as `%.17g`, `NA` for the
//! untested, logicals as `TRUE`/`FALSE`. The command writes them, and so does the in-memory test, so both
//! routes give the same bytes.

use crate::run::Called;
use scio::{fmt17, Json};
use std::io;
use std::path::Path;

pub const TABLE: &str = "emptydrops.tsv.gz";
pub const AMBIENT: &str = "ambient.tsv";

/// `emptyDrops`' `DataFrame`, one row per barcode in input order: `barcode`, `Total`, `LogProb`, `PValue`,
/// `Limited`, `FDR` (the text before compression).
pub fn table_tsv(c: &Called) -> String {
    let mut s = String::with_capacity(c.n_barcodes() * 40);
    s.push_str("barcode\tTotal\tLogProb\tPValue\tLimited\tFDR\n");
    for j in 0..c.n_barcodes() {
        let lim = match c.limited[j] {
            None => "NA",
            Some(true) => "TRUE",
            Some(false) => "FALSE",
        };
        s.push_str(&c.barcodes[j]);
        s.push('\t');
        s.push_str(&c.totals[j].to_string());
        for v in [fmt17(c.log_prob[j]), fmt17(c.pvalue[j]), lim.to_string(), fmt17(c.fdr[j])] {
            s.push('\t');
            s.push_str(&v);
        }
        s.push('\n');
    }
    s
}

/// The metadata's `ambient`: one row per kept gene, with its row (1-based), id, symbol, the name
/// `emptydrops.R` gives it (`make.unique(Symbol)`) and its proportion.
pub fn ambient_tsv(c: &Called) -> String {
    let mut s = String::from("index\tid\tsymbol\tname\tproportion\n");
    for (g, &p) in c.genes.iter().zip(&c.ambient.proportions) {
        s.push_str(&format!("{}\t{}\t{}\t{}\t{}\n", g.row + 1, g.id, g.symbol, g.name, fmt17(p)));
    }
    s
}

/// The files' names and bytes: the table gzipped, the ambient proportions as text.
pub fn tables(c: &Called) -> Vec<(&'static str, Vec<u8>)> {
    vec![(TABLE, scio::deflate::gzip(table_tsv(c).as_bytes())), (AMBIENT, ambient_tsv(c).into_bytes())]
}

/// Writes [`tables`] into `dir`; returns each file's SHA-256.
pub fn write_tables(c: &Called, dir: &Path) -> io::Result<Vec<(&'static str, String)>> {
    let mut digests = Vec::new();
    for (name, bytes) in tables(c) {
        std::fs::write(dir.join(name), &bytes)?;
        digests.push((name, scio::sha256::hex(&bytes)));
    }
    Ok(digests)
}

/// R's digest of `.Random.seed`: SHA-256 of the integers joined by commas.
pub fn rng_digest(seed: &[i32]) -> String {
    let s: Vec<String> = seed.iter().map(|v| v.to_string()).collect();
    scio::sha256::hex(s.join(",").as_bytes())
}

/// `summary.json`'s `result`, with the R reference script's members (`ed_write_results`) where they mean
/// the same, then the port's own.
pub fn result_json(c: &Called) -> Json {
    let opt = |v: Option<f64>| v.map(Json::Num).unwrap_or(Json::Null);
    let opt17 = |v: Option<f64>| v.map(|x| Json::Str(fmt17(x))).unwrap_or(Json::Null);
    let total_max = c.totals.iter().copied().max().map(|v| Json::Int(v as i64)).unwrap_or(Json::Null);
    Json::obj(vec![
        ("n_barcodes", Json::Int(c.n_barcodes() as i64)),
        ("n_features", Json::Int(c.n_features as i64)),
        ("n_kept_genes", Json::Int(c.genes.len() as i64)),
        ("n_tested", Json::Int(c.n_tested() as i64)),
        ("n_limited", Json::Int(c.n_limited() as i64)),
        ("n_retained", Json::Int(c.n_retained() as i64)),
        ("n_cells", Json::Int(c.n_cells() as i64)),
        ("fdr", Json::Num(c.params.fdr)),
        (
            "metadata",
            Json::obj(vec![
                ("lower", Json::Num(c.params.lower)),
                ("niters", Json::Int(c.params.niters as i64)),
                ("alpha", Json::Str("Inf".into())),
                ("retain", opt(c.retain)),
                ("retain_17g", opt17(c.retain)),
            ]),
        ),
        ("knee", opt(c.ranks.knee)),
        ("inflection", opt(c.ranks.inflection)),
        ("knee_17g", opt17(c.ranks.knee)),
        ("inflection_17g", opt17(c.ranks.inflection)),
        ("total_max", total_max),
        ("sum_ambient", Json::Num(rcompat::summary::sum(&c.ambient.proportions, false))),
        (
            "rng",
            Json::obj(vec![
                ("seed", Json::Int(c.params.seed as i64)),
                ("before_sha256", Json::Str(rng_digest(&c.rng_before))),
                ("after_sha256", Json::Str(rng_digest(&c.rng_after))),
                ("uniforms", Json::Int(6 * c.params.niters as i64)),
            ]),
        ),
        ("n_discarded_genes", Json::Int((c.n_features - c.genes.len()) as i64)),
        ("n_assumed_empty", Json::Int(c.tested.iter().filter(|&&t| !t).count() as i64)),
        ("n_runs", Json::Int(c.permuted.run_values.len() as i64)),
        ("good_turing", Json::obj(vec![("n0", Json::Int(c.ambient.good_turing.n0 as i64)), ("P0", Json::Num(c.ambient.good_turing.p0))])),
    ])
}
