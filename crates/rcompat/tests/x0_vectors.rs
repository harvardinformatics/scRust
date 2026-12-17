//! X0 (docs/PLAN.md F5; milestone M34): rcompat's additions for decontX against vectors from R 4.5.3 with
//! MCMCprecision 0.4.2 and Rcpp's sugar (validation/R/x0_vectors.R), fixtures in tests/fixtures/rcompat/.
//! Bit for bit, with R's stream after each draw; no BLAS.

use rcompat::beta::RBeta;
use rcompat::dirichlet::{dirichlet_fp, fit_dirichlet, inv_digamma};
use rcompat::rcpp;
use rcompat::rng::RRng;
use rcompat::summary::{col_means, col_sums, row_sums};

fn fixture(name: &str) -> Vec<Vec<String>> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/fixtures/rcompat/").to_string() + name;
    // the committed fixtures are gzipped (M40): read_maybe_gz reads path.gz
    let text = String::from_utf8(scio::tenx::read_maybe_gz(std::path::Path::new(&path)).unwrap_or_else(|e| panic!("{path}: {e}"))).unwrap();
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
    if s == "-" { Vec::new() } else { s.split(',').map(f).collect() }
}

fn il(s: &str) -> Vec<i32> {
    if s == "-" { Vec::new() } else { s.split(',').map(|v| v.parse().unwrap()).collect() }
}

fn assert_bits(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    for (i, (&g, &w)) in got.iter().zip(want).enumerate() {
        assert!(g.to_bits() == w.to_bits(), "{what}[{i}]: got {g:e} ({:016x}), want {w:e} ({:016x})",
                g.to_bits(), w.to_bits());
    }
}

#[test]
fn rbeta_against_r() {
    // one state for the whole file, as R's process keeps it from case to case
    let mut st = RBeta::new();
    for row in fixture("x0_rbeta.tsv") {
        let seed: i32 = row[0].parse().unwrap();
        let n: usize = row[1].parse().unwrap();
        let (a, b) = (fl(&row[2]), fl(&row[3]));
        let mut rng = RRng::new(seed);
        let what = format!("rbeta({n}, {a:?}, {b:?}) after set.seed({seed})");
        assert_bits(&st.rbeta(&mut rng, n, &a, &b), &fl(&row[4]), &what);
        assert_eq!(rng.random_seed(), il(&row[5]), "{what}: .Random.seed after");
        let next: Vec<f64> = (0..3).map(|_| rng.unif_rand()).collect();
        assert_bits(&next, &fl(&row[6]), &format!("{what}: uniforms after"));
    }
}

#[test]
fn inv_digamma_against_r() {
    for row in fixture("x0_inv_digamma.tsv") {
        let iter: i32 = row[1].parse().unwrap();
        assert_bits(&inv_digamma(&fl(&row[2]), iter), &fl(&row[3]), &format!("inv_digamma {} iter {iter}", row[0]));
    }
}

#[test]
fn dirichlet_fp_against_r() {
    for row in fixture("x0_dirichlet_fp.tsv") {
        let maxit: i32 = row[1].parse().unwrap();
        let r = dirichlet_fp(&fl(&row[3]), &fl(&row[4]), maxit, f(&row[2]));
        assert_bits(&r.alpha, &fl(&row[5]), &format!("dirichlet_fp {}", row[0]));
        assert_eq!(r.max_iter_reached, row[6] == "1", "dirichlet_fp {}: the warning", row[0]);
    }
}

#[test]
fn fit_dirichlet_against_r() {
    for row in fixture("x0_fit_dirichlet.tsv") {
        let name = &row[0];
        let (nrow, ncol): (usize, usize) = (row[1].parse().unwrap(), row[2].parse().unwrap());
        let constant = if row[3] == "-" { None } else { Some(f(&row[3])) };
        let x = fl(&row[4]);
        let mut rng = RRng::from_random_seed(&il(&row[13])).unwrap();
        let r = fit_dirichlet(&x, nrow, ncol, constant, 100000, 0.1, &mut rng).unwrap();
        let used = fl(&row[5]);
        assert_eq!(used.len(), 1, "{name}: const");
        match r.constant {
            Some(c) => assert_bits(&[c], &used, &format!("{name}: const used")),
            None => assert!(rcompat::is_na(used[0]), "{name}: R shifted the zeros, the port did not"),
        }
        assert_bits(&r.logx_mean, &fl(&row[6]), &format!("{name}: logx.mean"));
        assert_bits(&r.x_mean, &fl(&row[7]), &format!("{name}: x.mean"));
        assert_bits(&r.x_squares, &fl(&row[8]), &format!("{name}: x.squares"));
        assert_bits(&r.start, &fl(&row[9]), &format!("{name}: start"));
        assert_bits(&r.alpha, &fl(&row[10]), &format!("{name}: alpha"));
        assert_bits(&[r.sum], &[f(&row[11])], &format!("{name}: sum"));
        assert_eq!(r.fixed_point.max_iter_reached, row[12] == "1", "{name}: the warning");
        assert_eq!(rng.random_seed(), il(&row[14]), "{name}: .Random.seed after (the restart's draws)");
        eprintln!("{name}: restart {}, {} fixed-point steps", r.restart.is_some(), r.fixed_point.iterations);
    }
}

#[test]
fn sums_against_r() {
    for row in fixture("x0_sums.tsv") {
        let name = &row[0];
        let (nrow, ncol): (usize, usize) = (row[1].parse().unwrap(), row[2].parse().unwrap());
        let v = fl(&row[3]);
        assert_bits(&[rcpp::sum(&v)], &[f(&row[4])], &format!("{name}: Rcpp sum"));
        assert_bits(&[rcpp::max(&v)], &[f(&row[5])], &format!("{name}: Rcpp max"));
        assert_bits(&rcpp::col_sums(&v, nrow, ncol), &fl(&row[6]), &format!("{name}: Rcpp colSums"));
        assert_bits(&rcpp::row_sums(&v, nrow, ncol), &fl(&row[7]), &format!("{name}: Rcpp rowSums"));
        assert_bits(&row_sums(&v, nrow, ncol), &fl(&row[8]), &format!("{name}: rowSums"));
        assert_bits(&col_sums(&v, nrow, ncol), &fl(&row[9]), &format!("{name}: colSums"));
        assert_bits(&col_means(&v, nrow, ncol), &fl(&row[10]), &format!("{name}: colMeans"));
    }
}
