//! S0 (docs/PLAN.md G5; milestone M42): nmath's additions for SoupX against vectors from R 4.5.3
//! (validation/R/s0_vectors.R), fixtures in tests/fixtures/nmath/. Bit for bit, with R's stream after
//! each rbinom case; no BLAS.

use nmath::gammadist::{dgamma, pgamma, ppois, qgamma};
use nmath::hyper::{dhyper, phyper};
use nmath::pnorm::pnorm;
use nmath::rbinom::RBinom;
use nmath::rng::RRng;
use nmath::which::which_max;

fn fixture(name: &str) -> Vec<Vec<String>> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/fixtures/nmath/").to_string() + name;
    // committed gzipped (M40): read_maybe_gz reads path.gz
    let text = String::from_utf8(
        scio::tenx::read_maybe_gz(std::path::Path::new(&path)).unwrap_or_else(|e| panic!("{path}: {e}")),
    )
    .unwrap();
    let rows: Vec<Vec<String>> = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect();
    assert!(!rows.is_empty(), "{path} has no cases");
    rows
}

fn f(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).unwrap_or_else(|_| panic!("bad hex double {s}")))
}
fn fl(s: &str) -> Vec<f64> {
    s.split(',').map(f).collect()
}
fn b(s: &str) -> bool {
    s == "1"
}

fn check(got: f64, want: f64, what: &str) -> usize {
    // NaN payloads aside, every value bit for bit
    if got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()) {
        0
    } else {
        eprintln!("{what}: got {got:e} ({:016x}), want {want:e} ({:016x})", got.to_bits(), want.to_bits());
        1
    }
}

#[test]
fn dgamma_against_r() {
    let mut bad = 0;
    let rows = fixture("s0_dgamma.tsv");
    for r in &rows {
        let (x, sh, sc, lg) = (f(&r[0]), f(&r[1]), f(&r[2]), b(&r[3]));
        bad += check(dgamma(x, sh, sc, lg), f(&r[4]), &format!("dgamma({x:e}, {sh:e}, scale = {sc:e}, log = {lg})"));
    }
    assert_eq!(bad, 0, "{bad} of {} dgamma values differ", rows.len());
}

#[test]
fn pgamma_against_r() {
    let mut bad = 0;
    let rows = fixture("s0_pgamma.tsv");
    for r in &rows {
        let (x, sh, lw, lg) = (f(&r[0]), f(&r[1]), b(&r[2]), b(&r[3]));
        bad += check(pgamma(x, sh, 1.0, lw, lg), f(&r[4]), &format!("pgamma({x:e}, {sh:e}, {lw}, {lg})"));
    }
    assert_eq!(bad, 0, "{bad} of {} pgamma values differ", rows.len());
}

#[test]
fn ppois_against_r() {
    let mut bad = 0;
    let rows = fixture("s0_ppois.tsv");
    for r in &rows {
        let (q, la, lw, lg) = (f(&r[0]), f(&r[1]), b(&r[2]), b(&r[3]));
        bad += check(ppois(q, la, lw, lg), f(&r[4]), &format!("ppois({q:e}, {la:e}, {lw}, {lg})"));
    }
    assert_eq!(bad, 0, "{bad} of {} ppois values differ", rows.len());
}

#[test]
fn qgamma_against_r() {
    let mut bad = 0;
    let rows = fixture("s0_qgamma.tsv");
    for r in &rows {
        let (p, sh) = (f(&r[0]), f(&r[1]));
        let code: i32 = r[2].parse().unwrap();
        let (lw, lg) = (code % 2 == 1, code >= 2);
        bad += check(qgamma(p, sh, 1.0, lw, lg), f(&r[3]), &format!("qgamma({p:e}, {sh:e}, {lw}, log = {lg})"));
    }
    assert_eq!(bad, 0, "{bad} of {} qgamma values differ", rows.len());
}

#[test]
fn pnorm_against_r() {
    let mut bad = 0;
    let rows = fixture("s0_pnorm.tsv");
    for r in &rows {
        let (x, lw, lg) = (f(&r[0]), b(&r[1]), b(&r[2]));
        bad += check(pnorm(x, 0.0, 1.0, lw, lg), f(&r[3]), &format!("pnorm({x:e}, {lw}, {lg})"));
    }
    assert_eq!(bad, 0, "{bad} of {} pnorm values differ", rows.len());
}

#[test]
fn dbinom_against_r() {
    let mut bad = 0;
    let rows = fixture("s0_dbinom.tsv");
    for r in &rows {
        let (x, n, p, lg) = (f(&r[0]), f(&r[1]), f(&r[2]), b(&r[3]));
        // dbinom(): the checks, then dbinom_raw(x, n, p, 1 - p)
        let got = nmath::hyper::dbinom_raw(x, n, p, 1.0 - p, lg);
        bad += check(got, f(&r[4]), &format!("dbinom({x}, {n}, {p:e}, log = {lg})"));
    }
    assert_eq!(bad, 0, "{bad} of {} dbinom values differ", rows.len());
}

#[test]
fn hyper_against_r() {
    let mut bad = 0;
    let rows = fixture("s0_hyper.tsv");
    for r in &rows {
        let (q, m, n, k, lw, lg) = (f(&r[1]), f(&r[2]), f(&r[3]), f(&r[4]), b(&r[5]), b(&r[6]));
        let got = if r[0] == "p" { phyper(q, m, n, k, lw, lg) } else { dhyper(q, m, n, k, lg) };
        bad += check(got, f(&r[7]), &format!("{}hyper({q}, {m}, {n}, {k}, {lw}, {lg})", r[0]));
    }
    assert_eq!(bad, 0, "{bad} of {} hypergeometric values differ", rows.len());
}

#[test]
fn which_max_against_r() {
    for r in fixture("s0_which_max.tsv") {
        let want: i64 = r[1].parse().unwrap();
        let got = which_max(&fl(&r[0])).map(|i| i as i64).unwrap_or(-1);
        assert_eq!(got, want, "which.max({})", r[0]);
    }
}

#[test]
fn rbinom_against_r() {
    // one state for the whole file, as R's process keeps it from case to case; each case starts from
    // .Random.seed as R had it at the rbinom call (after set.seed, and the draws that made its
    // probabilities)
    let mut st = RBinom::new();
    let seeds = |s: &str| -> Vec<i32> { s.split(',').map(|v| v.parse().unwrap()).collect() };
    for r in fixture("s0_rbinom.tsv") {
        let n: usize = r[1].parse().unwrap();
        let size = f(&r[2]);
        let prob = fl(&r[3]);
        let mut rng = RRng::from_random_seed(&seeds(&r[5])).unwrap();
        let what = format!("rbinom({n}, {size}, ...) after set.seed({})", r[0]);
        let got = st.rbinom(&mut rng, n, &[size], &prob);
        let want: Vec<f64> = r[4].split(',').map(|v| v.parse::<f64>().unwrap()).collect();
        assert_eq!(got, want, "{what}");
        assert_eq!(rng.random_seed(), seeds(&r[6]), "{what}: .Random.seed after");
    }
}
