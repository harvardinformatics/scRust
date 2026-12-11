//! R1, R2, R4 and R5 (docs/PLAN.md E5; milestone M29) against M27's instrumented runs of emptyDrops
//! (`data/emptydrops/<object>/runs/instrumented-portable-c1/`, validation/R/instrumented_emptydrops.R), from
//! the raw matrix each run read (its `summary.json`). Tier T runs by default; tier P's six objects are
//! ignored by default (their raw matrices hold up to 142 M entries) and run through
//! validation/slurm/m29_stages.sbatch. Skips when data/ is absent, as in CI. Every comparison is exact
//! (bitwise for doubles; `%.17g` text parsed back, which is exact).
//!
//! Each stage is checked chained from the raw matrix and, where R's own input to it is dumped,
//! teacher-forced on that input:
//! - R1: the totals, the putative empty droplets, the discarded genes (and the kept genes' indices in
//!   `ambient.tsv`), the ambient profile, `goodTuring`'s counts, frequencies, `n0`, `P0` and proportions,
//!   `goodTuringProportions`, and `.safe_good_turing`'s proportions (the metadata's `ambient`);
//! - R2: the tested barcodes, `obs.P` (also on R's proportions), `rest.P`, and `LogProb` in
//!   `emptydrops.tsv.gz`;
//! - R4: `barcodeRanks`' curve (`x`, `y`, the stepwise and cumulative distances), both
//!   `.interpolate_on_curve` calls (targets and results), the knee, the inflection and `retain`;
//! - R5: given R's `PValue`, the p-values given to `p.adjust` (`r5_pvalue_for_bh`), `FDR`, and the cells at
//!   the workflow's cut (0.001) and the earlier one (0.01).

use emptydrops::ambient::{ambient_stats, putative_empty, rounded, safe_good_turing, totals};
use emptydrops::calls::{cells, fdr, pvalues_for_bh};
use emptydrops::knee::{barcode_ranks, Interpolated, KneeParams};
use emptydrops::logprob::{log_prob, obs_p, rest_p};
use rcompat::summary::NA_REAL;
use scio::json::Json;
use scio::npy::Npy;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

const TIER_P: [&str; 6] = ["SRR18256555", "sc109", "10xmousebrain", "sscovelli", "amellifera", "ghirsutum2"];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn run_dir(obj: &str) -> PathBuf {
    root().join(format!("data/emptydrops/{obj}/runs/instrumented-portable-c1"))
}

fn npy(dir: &Path, name: &str) -> Npy {
    Npy::read(&dir.join(format!("{name}.npy"))).unwrap_or_else(|e| panic!("{}/{name}.npy: {e:?}", dir.display()))
}

fn i32s(a: &Npy) -> Vec<i32> {
    a.col_i32(0, 0, a.nrow())
}

fn bools(a: &Npy) -> Vec<bool> {
    i32s(a).into_iter().map(|v| v == 1).collect()
}

fn json(path: &Path) -> Json {
    Json::parse(&fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))).unwrap()
}

fn ints(j: &Json) -> Vec<i32> {
    match j {
        Json::Vector(v) | Json::List(v) => v.iter().map(|x| x.as_f64().unwrap() as i32).collect(),
        other => vec![other.as_f64().unwrap() as i32],
    }
}

fn texts(j: &Json) -> Vec<f64> {
    match j {
        Json::Vector(v) | Json::List(v) => v.iter().map(|x| num(x.as_str().unwrap())).collect(),
        other => vec![num(other.as_str().unwrap())],
    }
}

/// A `%.17g` field, `NA` as `NA_real_`.
fn num(s: &str) -> f64 {
    if s == "NA" { NA_REAL } else { s.parse().unwrap_or_else(|_| panic!("not a number: {s}")) }
}

/// Bitwise, except that any NaN matches any NaN (R's `NA` and the NaN `p.adjust` passes through are both
/// written `NA`).
fn same(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    for (k, (g, w)) in got.iter().zip(want).enumerate() {
        assert!(g.to_bits() == w.to_bits() || (g.is_nan() && w.is_nan()), "{what}[{k}]: got {g:e}, R {w:e}");
    }
}

fn same_interp(got: &Interpolated, d: &Path, k: usize, what: &str) {
    same(&got.target, &npy(d, &format!("r4_interpolate_{k}_target")).f64s(), &format!("{what}: targets"));
    same(&got.x, &npy(d, &format!("r4_interpolate_{k}_x_out")).f64s(), &format!("{what}: x"));
    same(&got.y, &npy(d, &format!("r4_interpolate_{k}_y_out")).f64s(), &format!("{what}: y"));
}

/// `emptydrops.tsv.gz`: barcode, Total, LogProb, PValue, Limited, FDR.
struct Table {
    barcode: Vec<String>,
    total: Vec<i32>,
    log_prob: Vec<f64>,
    pvalue: Vec<f64>,
    fdr: Vec<f64>,
}

fn table(path: &Path) -> Table {
    let text = String::from_utf8(scio::tenx::read_maybe_gz(path).unwrap()).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("barcode\tTotal\tLogProb\tPValue\tLimited\tFDR"));
    let mut t = Table { barcode: vec![], total: vec![], log_prob: vec![], pvalue: vec![], fdr: vec![] };
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        t.barcode.push(f[0].to_string());
        t.total.push(f[1].parse().unwrap());
        t.log_prob.push(num(f[2]));
        t.pvalue.push(num(f[3]));
        t.fdr.push(num(f[5]));
    }
    t
}

fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())).lines().map(String::from).collect()
}

fn check(obj: &str) {
    let d = run_dir(obj);
    let st = d.join("stages");
    let summary = json(&d.join("summary.json"));
    let raw = PathBuf::from(summary.get("run").unwrap().get("raw").unwrap().as_str().unwrap());
    let result = summary.get("result").unwrap();
    let t0 = Instant::now();
    let m0 = scio::sparse::read_mtx(&raw).unwrap_or_else(|e| panic!("{}: {e}", raw.display()));
    let barcodes = scio::tenx::read_barcodes(&raw).unwrap();
    let t_read = t0.elapsed().as_secs_f64();
    let t1 = Instant::now();

    // R1
    let m = rounded(&m0);
    let tot = totals(&m).unwrap();
    assert_eq!(tot, i32s(&npy(&st, "r1_totals")), "{obj}: totals");
    let empty = putative_empty(&tot, 100.0);
    assert_eq!(empty, bools(&npy(&st, "r1_assumed_empty")), "{obj}: assumed.empty");
    let amb = ambient_stats(&m, &empty).unwrap();
    assert_eq!(amb.discard, bools(&npy(&st, "r1_discard")), "{obj}: discard");
    let amb_tsv: Vec<Vec<String>> =
        lines(&d.join("ambient.tsv")).iter().skip(1).map(|l| l.split('\t').map(String::from).collect()).collect();
    let kept1: Vec<usize> = amb.kept.iter().map(|&r| r + 1).collect();
    assert_eq!(kept1, amb_tsv.iter().map(|f| f[0].parse::<usize>().unwrap()).collect::<Vec<_>>(), "{obj}: kept genes");
    same(&amb.profile, &npy(&st, "r1_ambient_profile").f64s(), &format!("{obj}: ambient profile"));
    let gtj = json(&st.join("r1_good_turing.json"));
    assert_eq!(amb.good_turing.count, ints(gtj.get("count").unwrap()), "{obj}: goodTuring count");
    assert_eq!(amb.good_turing.n, ints(gtj.get("n").unwrap()), "{obj}: goodTuring n");
    assert_eq!(amb.good_turing.n0, ints(gtj.get("n0").unwrap())[0], "{obj}: goodTuring n0");
    same(&[amb.good_turing.p0], &texts(gtj.get("P0_17g").unwrap()), &format!("{obj}: goodTuring P0"));
    same(&amb.good_turing.proportion, &texts(gtj.get("proportion_17g").unwrap()), &format!("{obj}: goodTuring proportion"));
    let r_gtp = npy(&st, "r1_good_turing_proportion").f64s();
    same(&amb.good_turing_proportions, &r_gtp, &format!("{obj}: goodTuringProportions"));
    let r_prop = npy(&st, "r1_ambient_prop").f64s();
    same(&amb.proportions, &r_prop, &format!("{obj}: ambient proportions"));
    same(&safe_good_turing(&npy(&st, "r1_ambient_profile").f64s(), &r_gtp), &r_prop, &format!("{obj}: .safe_good_turing on R's input"));
    let amb_text: Vec<f64> = amb_tsv.iter().map(|f| num(&f[4])).collect();
    same(&amb.proportions, &amb_text, &format!("{obj}: ambient.tsv"));
    let still_zero = amb.good_turing_proportions.iter().filter(|&&p| p <= 0.0).count();

    // R2
    let keep: Vec<bool> = empty.iter().map(|&e| !e).collect();
    assert_eq!(keep, bools(&npy(&st, "r2_keep")), "{obj}: tested barcodes");
    let r_obs = npy(&st, "r2_obs_p").f64s();
    let obs = obs_p(&m, &amb.kept, &keep, &amb.proportions);
    same(&obs, &r_obs, &format!("{obj}: obs.P"));
    same(&obs_p(&m, &amb.kept, &keep, &r_prop), &r_obs, &format!("{obj}: obs.P on R's proportions"));
    let tested_totals: Vec<i32> = tot.iter().zip(&keep).filter(|(_, &k)| k).map(|(&t, _)| t).collect();
    let rest = rest_p(&tested_totals);
    same(&rest, &npy(&st, "r2_rest_p").f64s(), &format!("{obj}: rest.P"));
    let tab = table(&d.join("emptydrops.tsv.gz"));
    assert_eq!(tab.barcode, barcodes, "{obj}: barcodes");
    assert_eq!(tab.total, tot, "{obj}: Total");
    let lp = log_prob(&obs, &rest);
    let mut all_lp = vec![NA_REAL; tot.len()];
    let mut it = lp.iter();
    for (j, &k) in keep.iter().enumerate() {
        if k {
            all_lp[j] = *it.next().unwrap();
        }
    }
    same(&all_lp, &tab.log_prob, &format!("{obj}: LogProb"));

    // R4
    let br = barcode_ranks(&tot, KneeParams::with_lower(100.0)).unwrap();
    same(&br.x, &npy(&st, "r4_x").f64s(), &format!("{obj}: knee curve x"));
    same(&br.y, &npy(&st, "r4_y").f64s(), &format!("{obj}: knee curve y"));
    same(&br.dist, &npy(&st, "r4_stepdist").f64s(), &format!("{obj}: stepwise distances"));
    same(&br.cumdist, &npy(&st, "r4_cumdist").f64s(), &format!("{obj}: cumulative distances"));
    same_interp(br.right.as_ref().unwrap(), &st, 1, &format!("{obj}: windows' right ends"));
    same_interp(br.mid.as_ref().unwrap(), &st, 2, &format!("{obj}: windows' midpoints"));
    let knee = br.knee.unwrap();
    same(&[knee], &[num(result.get("knee_17g").unwrap().as_str().unwrap())], &format!("{obj}: knee"));
    same(&[br.inflection.unwrap()], &[num(result.get("inflection_17g").unwrap().as_str().unwrap())], &format!("{obj}: inflection"));
    let retain = num(result.get("metadata").unwrap().get("retain_17g").unwrap().as_str().unwrap());
    same(&[knee], &[retain], &format!("{obj}: retain"));

    // R5, given R's PValue
    let p_bh = pvalues_for_bh(&tab.pvalue, &tot, br.knee);
    same(&p_bh, &npy(&st, "r5_pvalue_for_bh").f64s(), &format!("{obj}: p-values for BH"));
    let q = fdr(&p_bh);
    same(&q, &tab.fdr, &format!("{obj}: FDR"));
    let mut n_cells = Vec::new();
    for (cut, file) in [(0.001, "cells_fdr0.001.txt"), (0.01, "cells_fdr0.01.txt")] {
        let called: Vec<String> =
            cells(&q, cut).iter().zip(&barcodes).filter(|(&c, _)| c).map(|(_, b)| b.clone()).collect();
        assert_eq!(called, lines(&d.join(file)), "{obj}: cells at FDR < {cut}");
        n_cells.push(called.len());
    }
    eprintln!(
        "{obj}: R1 R2 R4 R5 exact: {} barcodes, {} genes kept of {}, {} with no proportion before .safe_good_turing, \
         {} tested, knee {knee:.17e}, {} and {} cells (FDR < 0.001, 0.01); read {t_read:.1} s, stages {:.1} s",
        tot.len(), amb.kept.len(), m.nrow, still_zero, obs.len(), n_cells[0], n_cells[1], t1.elapsed().as_secs_f64()
    );
}

fn have(obj: &str) -> bool {
    let ok = run_dir(obj).join("stages/r1_totals.npy").exists();
    if !ok {
        eprintln!("{obj}: M27's instrumented run absent: skipped");
    }
    ok
}

#[test]
fn m29_tier_t() {
    if have("test") {
        check("test");
    }
}

#[test]
#[ignore = "tier P: raw matrices of up to 142 M entries; run through validation/slurm/m29_stages.sbatch"]
fn m29_tier_p() {
    for obj in TIER_P {
        if have(obj) {
            check(obj);
        }
    }
}
