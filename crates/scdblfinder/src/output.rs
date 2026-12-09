//! The output files of a run (docs/PLAN.md D3; milestone M23), in the layout of the R reference
//! script (`validation/R/lib/scdblfinder.R`, `sdf_write_outputs`), so that runs compare file to
//! file, byte for byte:
//!
//! - `cells.tsv`: per real cell, in input order, `barcode` and the columns `.scDblAddCD` adds
//!   (`scDblFinder.class`, `.score`, `.weighted`, `.cxds_score`);
//! - `table.tsv`: `returnType = "table"`'s table, the artificial doublets included;
//! - `selected_features.tsv`: `rowData`'s `scDblFinder.selected`, per row of the counts scDblFinder
//!   was given;
//! - `messages.tsv`: the call's messages and warnings, in order (`message` or `warning`, a tab, the
//!   text).
//!
//! Doubles are written as `%.17g` (R's spellings for NA and the infinities), logicals as `TRUE` and
//! `FALSE`, factors as their labels. Every line ends with a newline, as `writeLines` writes it.
//! [`result_json`] is `summary.json`'s `result`, with the R script's members first.

use crate::run::Called;
use scio::{fmt17, Json};
use std::fmt::Write as _;
use std::io;
use std::path::Path;

pub const CELLS: &str = "cells.tsv";
pub const TABLE: &str = "table.tsv";
pub const SELECTED: &str = "selected_features.tsv";
pub const MESSAGES: &str = "messages.tsv";

fn tf(b: bool) -> &'static str {
    if b {
        "TRUE"
    } else {
        "FALSE"
    }
}

fn class(d: bool) -> &'static str {
    if d {
        "doublet"
    } else {
        "singlet"
    }
}

/// `cells.tsv`'s text.
pub fn cells_tsv(c: &Called) -> String {
    let t = &c.table;
    let s = &c.scored;
    let mut out = String::from("barcode\tscDblFinder.class\tscDblFinder.score\tscDblFinder.weighted\tscDblFinder.cxds_score\n");
    for i in 0..t.n_real {
        let _ = writeln!(out, "{}\t{}\t{}\t{}\t{}", t.names[i], class(s.doublet[i]), fmt17(s.score[i]), fmt17(t.knn.weighted[i]), fmt17(t.cxds_score[i]));
    }
    out
}

/// `table.tsv`'s columns, after `name`.
pub fn table_columns(c: &Called) -> Vec<String> {
    let mut v: Vec<String> = ["type", "weighted", "distanceToNearest", "distanceToNearestDoublet", "distanceToNearestReal", "nearestClass"].iter().map(|s| s.to_string()).collect();
    v.extend(c.table.knn.ratios.iter().map(|(k, _)| format!("ratio.k{k}")));
    v.extend(["lsizes", "nfeatures", "nAbove2", "src", "cxds_score", "include.in.training", "score", "class"].iter().map(|s| s.to_string()));
    v
}

/// `table.tsv`'s text.
pub fn table_tsv(c: &Called) -> String {
    let t = &c.table;
    let k = &t.knn;
    let s = &c.scored;
    let mut out = String::with_capacity(t.len() * 300);
    out.push_str("name\t");
    out.push_str(&table_columns(c).join("\t"));
    out.push('\n');
    for i in 0..t.len() {
        let real = i < t.n_real;
        out.push_str(&t.names[i]);
        out.push('\t');
        out.push_str(if real { "real" } else { "doublet" });
        for v in [k.weighted[i], k.distance_to_nearest[i], k.distance_to_nearest_doublet[i], k.distance_to_nearest_real[i]] {
            out.push('\t');
            out.push_str(&fmt17(v));
        }
        out.push('\t');
        out.push_str(if k.nearest_class[i] == 1 { "artificialDoublet" } else { "cell" });
        for (_, r) in &k.ratios {
            out.push('\t');
            out.push_str(&fmt17(r[i]));
        }
        for v in [t.sizes.lsizes[i], t.sizes.nfeatures[i], t.sizes.n_above2[i]] {
            out.push('\t');
            out.push_str(&fmt17(v));
        }
        out.push('\t');
        out.push_str(if real { "real" } else { "artificial" });
        out.push('\t');
        out.push_str(&fmt17(t.cxds_score[i]));
        out.push('\t');
        out.push_str(tf(s.include_in_training[i]));
        out.push('\t');
        out.push_str(&fmt17(s.score[i]));
        out.push('\t');
        out.push_str(class(s.doublet[i]));
        out.push('\n');
    }
    out
}

/// `selected_features.tsv`'s text.
pub fn selected_tsv(c: &Called) -> String {
    let mut out = String::from("feature\tscDblFinder.selected\n");
    for (f, &s) in c.feature_names.iter().zip(&c.selected) {
        let _ = writeln!(out, "{f}\t{}", tf(s));
    }
    out
}

/// `messages.tsv`'s text.
pub fn messages_tsv(c: &Called) -> String {
    let mut out = String::new();
    for (k, m) in &c.messages {
        let _ = writeln!(out, "{k}\t{m}");
    }
    out
}

/// The four tables, by file name, as written.
pub fn tables(c: &Called) -> Vec<(&'static str, String)> {
    vec![(CELLS, cells_tsv(c)), (TABLE, table_tsv(c)), (SELECTED, selected_tsv(c)), (MESSAGES, messages_tsv(c))]
}

/// Writes the four tables into `dir`; returns each file's SHA-256.
pub fn write_tables(c: &Called, dir: &Path) -> io::Result<Vec<(&'static str, String)>> {
    let mut digests = Vec::new();
    for (name, text) in tables(c) {
        std::fs::write(dir.join(name), text.as_bytes())?;
        digests.push((name, scio::sha256::hex(text.as_bytes())));
    }
    Ok(digests)
}

/// R's `sdf_digest(.Random.seed)`: SHA-256 of the integers joined by commas.
pub fn rng_digest(seed: &[i32]) -> String {
    let s: Vec<String> = seed.iter().map(|v| v.to_string()).collect();
    scio::sha256::hex(s.join(",").as_bytes())
}

/// `summary.json`'s `result`: the R script's members (the route, the sizes, the artificial
/// doublets, each round's exclusions and training rows, the threshold, the calls, the table's
/// columns, the digests), then the port's own (each round's training call, the ks, `doNorm`, the
/// messages). `digests` are the tables' SHA-256 ([`write_tables`]).
pub fn result_json(c: &Called, digests: &[(&str, String)]) -> Json {
    let s = &c.scored;
    let digest = |name: &str| digests.iter().find(|(n, _)| *n == name).map(|(_, d)| Json::Str(d.clone())).unwrap_or(Json::Null);
    let th = s.threshold;
    let n_d = c.n_doublets();
    let rounds: Vec<Json> = s
        .rounds
        .iter()
        .enumerate()
        .map(|(k, r)| {
            let mut items = vec![
                ("iter", Json::Int(k as i64)),
                ("threshold", Json::Str(fmt17(r.threshold))),
                ("real_called", Json::Int((0..c.table.n_real).filter(|&i| r.call[i]).count() as i64)),
                ("w1_capped", Json::Bool(r.w1_capped)),
                ("w2_capped", Json::Bool(r.w2_capped)),
                ("excluded", Json::Int(r.excluded.len() as i64)),
                ("training_rows", Json::Int(r.training_rows as i64)),
                ("trained", Json::Bool(r.trained.is_some())),
            ];
            match (&r.trained, &r.error) {
                (Some(t), _) => {
                    items.push(("cv_rounds", Json::Int(t.cv_rounds as i64)));
                    items.push(("best", Json::Int(t.best as i64)));
                    items.push(("nrounds", Json::Int(t.nrounds as i64)));
                }
                (None, Some(e)) => items.push(("error", Json::Str(e.clone()))),
                (None, None) => {}
            }
            Json::obj(items)
        })
        .collect();
    Json::obj(vec![
        ("route", Json::Str(c.route.into())),
        ("n_cells", Json::Int(c.table.n_real as i64)),
        ("n_features_in", Json::Int(c.feature_names.len() as i64)),
        ("seed", Json::Int(c.params.seed as i64)),
        ("n_selected_features", Json::Int(c.selected.iter().filter(|&&v| v).count() as i64)),
        ("n_artificial", Json::Int(c.n_artificial as i64)),
        ("exclusions_per_round", Json::Vector(s.rounds.iter().map(|r| Json::Int(r.excluded.len() as i64)).collect())),
        ("training_calls", Json::Int(s.rounds.len() as i64)),
        ("training_rows", Json::Vector(s.rounds.iter().map(|r| Json::Int(r.training_rows as i64)).collect())),
        ("training_trained", Json::Vector(c.trained().into_iter().map(Json::Bool).collect())),
        ("threshold", Json::Str(fmt17(th))),
        ("threshold_3", Json::Num(rcompat::arith::round_digits(th, 3.0))),
        ("n_doublets", Json::Int(n_d as i64)),
        ("n_singlets", Json::Int((c.table.n_real - n_d) as i64)),
        ("class_levels", Json::strs(&c.class_levels())),
        ("table_columns", Json::strs(&table_columns(c))),
        ("rng_end_sha256", Json::Str(rng_digest(&c.rng_end))),
        ("cells_tsv_sha256", digest(CELLS)),
        ("table_tsv_sha256", digest(TABLE)),
        ("selected_features_tsv_sha256", digest(SELECTED)),
        ("messages_tsv_sha256", digest(MESSAGES)),
        ("n_features_rna", Json::Int(c.n_features_rna as i64)),
        ("n_artificial_requested", Json::Int(c.n_artificial_requested as i64)),
        ("ks", Json::Vector(c.ks.iter().map(|&k| Json::Int(k as i64)).collect())),
        ("do_norm", Json::Bool(c.do_norm)),
        ("gdbr", Json::Str(fmt17(s.gdbr))),
        ("dbr_sd", Json::Str(fmt17(s.dbr_sd))),
        ("training_features", Json::strs(&s.feature_names)),
        ("rounds", Json::List(rounds)),
        ("messages", Json::List(c.messages.iter().map(|(k, m)| Json::obj(vec![("kind", Json::Str(k.clone())), ("text", Json::Str(m.clone()))])).collect())),
    ])
}
