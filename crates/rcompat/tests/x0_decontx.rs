//! X0 on R's own runs (docs/PLAN.md F5; milestone M34): rcompat's decontX primitives against M33's twelve
//! instrumented runs (`data/decontx/<run>/runs/instrumented{,-own}-portable-c1/stages/`, tiers T and P;
//! docs/validation/decontx.md). For each run:
//!
//! - `rbeta(nC, 10, 10)` from `.Random.seed` as `with_seed(12345)` leaves it gives R's `theta`
//!   (`x1_theta0.npy`), and R's stream after it (`x1_rng_after_rbeta.npy`);
//! - on every EM iteration, `fit_dirichlet(cbind(1 - contamination, contamination))` gives the steps
//!   R recorded (`x2_fit_dirichlet.tsv`: the constant, `logx.mean`, `x.mean`, `x.squares`, the start,
//!   `alpha` and `sum`, written `%.17g`) and the iteration's `delta` (`x2_delta.npy`), with no restart.
//!
//! The data are not committed (`data/` is listed in validation/manifest.toml); without them the test is
//! skipped, as in CI.

use rcompat::beta::RBeta;
use rcompat::dirichlet::fit_dirichlet;
use rcompat::rng::RRng;
use std::fs;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// A .npy file: its dtype, Fortran flag, shape and raw little-endian data.
struct Npy {
    descr: String,
    fortran: bool,
    shape: Vec<usize>,
    data: Vec<u8>,
}

fn npy(path: &Path) -> Npy {
    let b = fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    assert_eq!(&b[..6], b"\x93NUMPY", "{}", path.display());
    let (hlen, start) = if b[6] == 1 {
        (u16::from_le_bytes([b[8], b[9]]) as usize, 10)
    } else {
        (u32::from_le_bytes([b[8], b[9], b[10], b[11]]) as usize, 12)
    };
    let h = std::str::from_utf8(&b[start..start + hlen]).unwrap();
    let field = |k: &str| {
        let i = h.find(k).unwrap() + k.len();
        h[i..].trim_start().to_string()
    };
    let d = field("'descr':");
    let descr = d[1..].split('\'').next().unwrap().to_string();
    let fortran = field("'fortran_order':").starts_with("True");
    let s = field("'shape':");
    let shape = s[1..s.find(')').unwrap()].split(',').filter_map(|t| t.trim().parse().ok()).collect();
    Npy { descr, fortran, shape, data: b[start + hlen..].to_vec() }
}

fn i32s(n: &Npy) -> Vec<i32> {
    assert_eq!(n.descr, "<i4");
    n.data.chunks_exact(4).map(|c| i32::from_le_bytes(c.try_into().unwrap())).collect()
}

fn f64s(n: &Npy) -> Vec<f64> {
    assert_eq!(n.descr, "<f8");
    n.data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect()
}

fn assert_bits(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    for (i, (&g, &w)) in got.iter().zip(want).enumerate() {
        assert!(g.to_bits() == w.to_bits(), "{what}[{i}]: got {g:e}, want {w:e}");
    }
}

/// `%.17g`, or `NA`.
fn g17(s: &str) -> Option<f64> {
    if s == "NA" { None } else { Some(s.parse().unwrap_or_else(|_| panic!("bad number {s}"))) }
}

fn check_run(run: &Path) -> (usize, usize) {
    let name = format!(
        "{}/{}",
        run.parent().unwrap().parent().unwrap().file_name().unwrap().to_string_lossy(),
        run.file_name().unwrap().to_string_lossy()
    );
    let st = run.join("stages");

    // theta from rbeta, and the stream after it
    let theta0 = f64s(&npy(&st.join("x1_theta0.npy")));
    let mut rng = RRng::from_random_seed(&i32s(&npy(&st.join("x1_rng_before_rbeta.npy")))).unwrap();
    let mut rb = RBeta::new();
    let theta = rb.rbeta(&mut rng, theta0.len(), &[10.0], &[10.0]);
    assert_bits(&theta, &theta0, &format!("{name}: rbeta(nC, 10, 10)"));
    assert_eq!(rng.random_seed(), i32s(&npy(&st.join("x1_rng_after_rbeta.npy"))), "{name}: .Random.seed after rbeta");

    // fit_dirichlet on every iteration
    let c = npy(&st.join("x2_contamination.npy"));
    assert!(c.fortran && c.shape.len() == 2, "{name}: x2_contamination layout");
    let (nc, iters) = (c.shape[0], c.shape[1]);
    assert_eq!(nc, theta0.len(), "{name}: cells");
    let contamination = f64s(&c);
    let delta = f64s(&npy(&st.join("x2_delta.npy")));
    assert_eq!(delta.len(), 2 * iters, "{name}: x2_delta");
    let text = scio::tenx::read_text(st.join("x2_fit_dirichlet.tsv")).unwrap();
    let rows: Vec<Vec<&str>> = text.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), iters, "{name}: one fit_dirichlet call per iteration");
    let mut fp_steps = 0;
    for it in 0..iters {
        let col = &contamination[it * nc..(it + 1) * nc];
        let mut x: Vec<f64> = col.iter().map(|&v| 1.0 - v).collect();
        x.extend_from_slice(col);
        let mut unused = RRng::new(0);
        let fit = fit_dirichlet(&x, nc, 2, None, 100000, 0.1, &mut unused).unwrap();
        let r = &rows[it];
        let what = format!("{name}: iteration {}", it + 1);
        assert_eq!(r[0].parse::<usize>().unwrap(), it + 1, "{what}: call index");
        assert_eq!(fit.constant.map(f64::to_bits), g17(r[1]).map(f64::to_bits), "{what}: const");
        let pair = |a: usize| [g17(r[a]).unwrap(), g17(r[a + 1]).unwrap()];
        assert_bits(&fit.logx_mean, &pair(2), &format!("{what}: logx.mean"));
        assert_bits(&fit.x_mean, &pair(4), &format!("{what}: x.mean"));
        assert_bits(&fit.x_squares, &pair(6), &format!("{what}: x.squares"));
        assert_bits(&fit.start, &pair(8), &format!("{what}: start"));
        assert_bits(&fit.alpha, &pair(10), &format!("{what}: alpha"));
        assert_bits(&[fit.sum], &[g17(r[12]).unwrap()], &format!("{what}: sum"));
        assert_bits(&fit.alpha, &delta[2 * it..2 * it + 2], &format!("{what}: delta"));
        assert!(fit.restart.is_none() && !fit.fixed_point.max_iter_reached, "{what}: no restart, no warning");
        fp_steps += fit.fixed_point.iterations as usize;
    }
    eprintln!("{name}: X0 holds ({nc} cells, {iters} fit_dirichlet calls, {fp_steps} fixed-point steps)");
    (iters, fp_steps)
}

#[test]
fn x0_on_m33_runs() {
    let base = root().join("data/decontx");
    if !base.exists() {
        eprintln!("data/decontx absent: skipped");
        return;
    }
    let mut runs: Vec<PathBuf> = Vec::new();
    for e in fs::read_dir(&base).unwrap().filter_map(|e| e.ok()) {
        for mode in ["instrumented-portable-c1", "instrumented-own-portable-c1"] {
            let p = e.path().join("runs").join(mode);
            if p.join("stages/x2_fit_dirichlet.tsv").exists() {
                runs.push(p);
            }
        }
    }
    runs.sort();
    assert!(!runs.is_empty(), "no instrumented runs under data/decontx");
    let (mut calls, mut steps) = (0, 0);
    for r in &runs {
        let (c, s) = check_run(r);
        calls += c;
        steps += s;
    }
    eprintln!("X0 on {} runs: {calls} fit_dirichlet calls, {steps} fixed-point steps", runs.len());
}
