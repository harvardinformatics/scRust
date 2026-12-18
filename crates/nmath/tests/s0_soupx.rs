//! S0 on R's own runs (docs/PLAN.md G5; milestone M42): the primitives SoupX calls, recomputed from M41's
//! instrumented runs' inputs (data/soupx/<run>/runs/instrumented-portable-c1/, validation/R/instrumented_soupx.R)
//! and compared bit for bit with what R computed there:
//!   - estimateNonExpressingCells: ppois(cnts - 1, exp, lower.tail = FALSE) per marker and cell, and its BH
//!     by marker (stages/nonExpressing/p_ppois.npy, p_bh.npy);
//!   - autoEstCont: ppois(obsCnts, expCnts * 0.8) and its BH over every marker and cluster (pp.npy, qq.npy);
//!     the interval qgamma(0.975, x + 1)/expCnt and qgamma(0.025, x)/expCnt (estimates.tsv's rhoHigh and
//!     rhoLow); the posterior, mean(dgamma(rho, k + obsCnt, scale = theta/(1 + theta*expCnt))) over the
//!     used estimates at each of seq(0, 1, .001) (posterior.npy), and which.max within the window (rhoEst);
//!   - quickMarkers: phyper(nObs - 1, nTot, ncol(toc) - nTot, clCnts, lower.tail = FALSE) and its BH by
//!     cluster (stages/quickMarkers/qvals.npy).
//! The runs live in data/ (gitignored): the test skips the runs it cannot find (in CI, all), and
//! SCRUST_S0_RUNS=all requires all ten.

use std::path::{Path, PathBuf};

use nmath::gammadist::{dgamma, ppois, qgamma};
use nmath::hyper::phyper;
use nmath::padjust::p_adjust_bh;
use nmath::summary::mean;
use nmath::which::which_max;
use scio::npy::Npy;

const RUNS: [&str; 10] = [
    "tenx_test",
    "emptydrops_test",
    "tenx_SRR18256555",
    "emptydrops_10xmousebrain",
    "emptydrops_sscovelli",
    "tenx_amellifera",
    "tenx_ghirsutum2",
    "tenx_ghirsutum1",
    "emptydrops_sc109",
    "emptydrops_chickenamygdala",
];

fn run_dir(run: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/soupx").join(run).join("runs/instrumented-portable-c1")
}

fn npy(dir: &Path, rel: &str) -> Npy {
    Npy::read(&dir.join(rel)).unwrap_or_else(|e| panic!("{}: {e:?}", dir.join(rel).display()))
}

fn col(n: &Npy, j: usize) -> Vec<f64> {
    (0..n.nrow()).map(|i| n.get(i, j)).collect()
}
fn row(n: &Npy, i: usize) -> Vec<f64> {
    (0..n.ncol()).map(|j| n.get(i, j)).collect()
}

/// A %.17g number written by the reference scripts: the exact double.
fn num(s: &str) -> f64 {
    match s {
        "NA" | "NaN" => f64::NAN,
        "Inf" => f64::INFINITY,
        "-Inf" => f64::NEG_INFINITY,
        _ => s.parse().unwrap_or_else(|_| panic!("bad number {s}")),
    }
}

fn json_num(text: &str, key: &str) -> f64 {
    let k = format!("\"{key}\": \"");
    let a = text.find(&k).unwrap_or_else(|| panic!("no {key}")) + k.len();
    num(&text[a..a + text[a..].find('"').unwrap()])
}

fn same(got: f64, want: f64) -> bool {
    got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan())
}

struct Count {
    n: usize,
    bad: usize,
}
impl Count {
    fn check(&mut self, got: f64, want: f64, what: &dyn Fn() -> String) {
        self.n += 1;
        if !same(got, want) {
            if self.bad < 10 {
                eprintln!("{}: got {got:e} ({:016x}), want {want:e} ({:016x})", what(), got.to_bits(), want.to_bits());
            }
            self.bad += 1;
        }
    }
}

fn check_run(run: &str, c: &mut Count) {
    let d = run_dir(run);
    let st = d.join("stages");

    // estimateNonExpressingCells (the accepted attempt)
    let ne = st.join("nonExpressing");
    let cnts = npy(&ne, "cnts.npy");
    let ex = npy(&ne, "exp.npy");
    let p_ppois = npy(&ne, "p_ppois.npy");
    let p_bh = npy(&ne, "p_bh.npy");
    for i in 0..cnts.nrow() {
        for j in 0..cnts.ncol() {
            let p = ppois(cnts.get(i, j) - 1.0, ex.get(i, j), false, false);
            c.check(p, p_ppois.get(i, j), &|| format!("{run}: nonExpressing ppois[{i},{j}]"));
        }
        // t(apply(clustExp, 1, p.adjust, method = "BH")): each marker's row across the cells, from R's
        // p-values (so a difference here is BH's, not ppois')
        let bh = p_adjust_bh(&row(&p_ppois, i));
        for (j, &v) in bh.iter().enumerate() {
            c.check(v, p_bh.get(i, j), &|| format!("{run}: nonExpressing BH[{i},{j}]"));
        }
    }

    // autoEstCont
    let ad = st.join("autoEstCont");
    let obs = npy(&ad, "obs_cnts.npy");
    let exc = npy(&ad, "exp_cnts.npy");
    let pp = npy(&ad, "pp.npy");
    let qq = npy(&ad, "qq.npy");
    let mut pv = Vec::new(); // column-major, as p.adjust sees the matrix
    for j in 0..obs.ncol() {
        for i in 0..obs.nrow() {
            let p = ppois(obs.get(i, j), exc.get(i, j) * 0.8, true, false);
            c.check(p, pp.get(i, j), &|| format!("{run}: autoEstCont pp[{i},{j}]"));
            pv.push(pp.get(i, j));
        }
    }
    let bh = p_adjust_bh(&pv);
    for j in 0..obs.ncol() {
        for i in 0..obs.nrow() {
            c.check(bh[j * obs.nrow() + i], qq.get(i, j), &|| format!("{run}: autoEstCont qq[{i},{j}]"));
        }
    }

    // estimates.tsv (fit$dd): the interval and the posterior
    let text = scio::tenx::read_text(&d.join("estimates.tsv")).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let ix = |name: &str| head.iter().position(|h| *h == name).unwrap();
    let (i_obs, i_exp, i_use, i_hi, i_lo) = (ix("obsCnt"), ix("expCnt"), ix("useEst"), ix("rhoHigh"), ix("rhoLow"));
    let alpha = (1.0 - 0.95) / 2.0;
    let mut used: Vec<(f64, f64)> = Vec::new();
    for (r, l) in lines.enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        let (x, e) = (num(f[i_obs]), num(f[i_exp]));
        let hi = qgamma(1.0 - alpha, x + 1.0, 1.0, true, false) / e;
        let lo = (if x == 0.0 { 0.0 } else { qgamma(alpha, x, 1.0, true, false) }) / e;
        c.check(hi, num(f[i_hi]), &|| format!("{run}: rhoHigh[{r}] (x = {x}, e = {e})"));
        c.check(lo, num(f[i_lo]), &|| format!("{run}: rhoLow[{r}] (x = {x}, e = {e})"));
        if f[i_use] == "TRUE" {
            used.push((x, e));
        }
    }
    let values = std::fs::read_to_string(ad.join("values.json")).unwrap();
    let (k, theta) = (json_num(&values, "k"), json_num(&values, "theta"));
    let post = npy(&ad, "posterior.npy");
    let probes: Vec<f64> = (0..=1000).map(|i| i as f64 * 0.001).collect();
    // seq(0, 1, .001): R computes from + i*by; check the grid R used against posterior.tsv's rho column
    let ptext = scio::tenx::read_text(&d.join("posterior.tsv")).unwrap();
    let rho_r: Vec<f64> = ptext.lines().skip(1).map(|l| num(l.split('\t').next().unwrap())).collect();
    for (i, (&a, &b)) in probes.iter().zip(&rho_r).enumerate() {
        c.check(a, b, &|| format!("{run}: rhoProbes[{i}]"));
    }
    let mut tmp = Vec::with_capacity(probes.len());
    for (i, &rho) in rho_r.iter().enumerate() {
        let dens: Vec<f64> = used.iter().map(|&(x, e)| dgamma(rho, k + x, theta / (1.0 + theta * e), false)).collect();
        let m = mean(&dens, false);
        c.check(m, post.get(i, 0), &|| format!("{run}: posterior[{i}]"));
        tmp.push(m);
    }
    let window: Vec<usize> = std::fs::read_to_string(ad.join("window.txt"))
        .unwrap()
        .lines()
        .map(|l| l.parse::<usize>().unwrap() - 1)
        .collect();
    let wv: Vec<f64> = window.iter().map(|&i| tmp[i]).collect();
    let est = rho_r[window[which_max(&wv).unwrap()]];
    c.check(est, json_num(&values, "rho_est"), &|| format!("{run}: rhoEst"));

    // quickMarkers' q-values
    let qd = st.join("quickMarkers");
    let n_obs = npy(&qd, "n_obs.npy");
    let cl = npy(&qd, "cl_counts.npy");
    let qvals = npy(&qd, "qvals.npy");
    let cl_counts = col(&cl, 0);
    let ncells: f64 = cl_counts.iter().sum();
    let n_tot: Vec<f64> = (0..n_obs.nrow()).map(|i| row(&n_obs, i).iter().sum()).collect();
    for (e, &clc) in cl_counts.iter().enumerate() {
        let ps: Vec<f64> =
            (0..n_obs.nrow()).map(|i| phyper(n_obs.get(i, e) - 1.0, n_tot[i], ncells - n_tot[i], clc, false, false)).collect();
        let q = p_adjust_bh(&ps);
        for (i, &v) in q.iter().enumerate() {
            c.check(v, qvals.get(i, e), &|| format!("{run}: quickMarkers qval[{i},{e}]"));
        }
    }
}

#[test]
fn s0_on_m41_runs() {
    let all = std::env::var("SCRUST_S0_RUNS").map(|v| v == "all").unwrap_or(false);
    let mut c = Count { n: 0, bad: 0 };
    let mut done = 0;
    for run in RUNS {
        if !run_dir(run).join("stages").is_dir() {
            assert!(!all, "{run}: M41's instrumented run is missing");
            eprintln!("{run}: no instrumented run under data/soupx/; skipped");
            continue;
        }
        check_run(run, &mut c);
        done += 1;
    }
    eprintln!("S0 on {done} of M41's runs: {} values, {} differ", c.n, c.bad);
    assert_eq!(c.bad, 0, "{} of {} values differ", c.bad, c.n);
}
