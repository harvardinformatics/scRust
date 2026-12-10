//! R0 on R's own runs (docs/PLAN.md E5; milestone M28): rcompat's emptyDrops primitives against M27's
//! instrumented runs and Monte Carlo harness (`data/emptydrops/<object>/runs/instrumented-portable-c1/`, tiers
//! T and P; docs/validation/emptydrops.md). For each object:
//!
//! - `generateSeedVectors(10000, 2)` after `set.seed(12345)` gives R's seeds (`stages/r3_seeds.npy`), and R's
//!   stream after them (`r3_rng_after_seeds.npy`); the streams are 1..10000;
//! - `discrete_distribution` over R's ambient proportions gives the harness's alias table;
//! - in the traced iterations (1, 2, 5,000 and 10,000), `pcg32` from R's seed and stream gives the harness's
//!   engine outputs, and the sampler its chosen genes, with the iteration's engine calls and draws;
//! - `std::log` of the proportions gives the harness's `logprob`;
//! - `order(totals, obs.P)` over the tested barcodes gives R's order, `rle` of the sorted totals R's runs,
//!   and `obs.P[o]` the values `montecarlo_pval` compares with.
//!
//! The data are not committed (`data/` is listed in validation/manifest.toml); without them the test is
//! skipped, as in CI.

use rcompat::boost::{DiscreteDistribution, Engine32};
use rcompat::dqrng::generate_seed_vectors;
use rcompat::libm;
use rcompat::order::order_int_f64;
use rcompat::pcg::Pcg32;
use rcompat::rle::rle_int;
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
fn i64s(n: &Npy) -> Vec<i64> {
    assert_eq!(n.descr, "<i8");
    n.data.chunks_exact(8).map(|c| i64::from_le_bytes(c.try_into().unwrap())).collect()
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

/// pcg32 recording its outputs.
struct Recording(Pcg32, Vec<i64>);
impl Engine32 for Recording {
    fn next_u32(&mut self) -> u32 {
        let v = self.0.next_u32();
        self.1.push(v as i64);
        v
    }
}

const TRACED: [usize; 4] = [1, 2, 5000, 10000];

fn check_object(run: &Path) {
    let obj = run.parent().unwrap().parent().unwrap().file_name().unwrap().to_string_lossy().to_string();
    let st = run.join("stages");
    let hs = run.join("harness");

    // seeds and R's stream after them
    let seeds_npy = npy(&st.join("r3_seeds.npy"));
    assert!(seeds_npy.fortran && seeds_npy.shape == vec![10000, 2], "{obj}: r3_seeds layout");
    let flat = i32s(&seeds_npy);
    let mut rng = RRng::new(12345);
    let seeds = generate_seed_vectors(&mut rng, 10000, 2);
    for (it, s) in seeds.iter().enumerate() {
        assert_eq!(s, &vec![flat[it], flat[it + 10000]], "{obj}: seed vector {}", it + 1);
    }
    assert_eq!(rng.random_seed(), i32s(&npy(&st.join("r3_rng_after_seeds.npy"))), "{obj}: .Random.seed after the seeds");
    let streams = i32s(&npy(&st.join("r3_streams.npy")));
    assert_eq!(streams, (1..=10000).collect::<Vec<i32>>(), "{obj}: streams");

    // the alias table and logprob
    let ambient = f64s(&npy(&st.join("r1_ambient_prop.npy")));
    let d = DiscreteDistribution::new(&ambient);
    let (p, a): (Vec<f64>, Vec<i32>) = d.table().iter().cloned().unzip();
    assert_bits(&p, &f64s(&npy(&hs.join("alias_first.npy"))), &format!("{obj}: alias probabilities"));
    assert_eq!(a, i32s(&npy(&hs.join("alias_second.npy"))), "{obj}: aliases");
    let logprob: Vec<f64> = ambient.iter().map(|&x| libm::log(x)).collect();
    assert_bits(&logprob, &f64s(&npy(&hs.join("logprob.npy"))), &format!("{obj}: logprob"));

    // traced iterations: engine outputs and chosen genes
    let calls = i64s(&npy(&hs.join("iter_engine_calls.npy")));
    let draws = i64s(&npy(&hs.join("iter_draws.npy")));
    for it in TRACED {
        let mut g = Recording(Pcg32::from_r(&seeds[it - 1], streams[it - 1]).unwrap(), Vec::new());
        let want_chosen = i32s(&npy(&hs.join(format!("trace_{it}_chosen.npy"))));
        assert_eq!(want_chosen.len() as i64, draws[it - 1], "{obj}: iteration {it}'s draws");
        let chosen: Vec<i32> = (0..want_chosen.len()).map(|_| d.sample(&mut g)).collect();
        assert_eq!(chosen, want_chosen, "{obj}: iteration {it}'s chosen genes");
        assert_eq!(g.1, i64s(&npy(&hs.join(format!("trace_{it}_engine.npy")))), "{obj}: iteration {it}'s engine outputs");
        assert_eq!(g.1.len() as i64, calls[it - 1], "{obj}: iteration {it}'s engine calls");
    }

    // order(totals, obs.P), the runs, and the sorted values
    let totals = i32s(&npy(&st.join("r1_totals.npy")));
    let keep = i32s(&npy(&st.join("r2_keep.npy")));
    let tested: Vec<i32> = totals.iter().zip(&keep).filter(|(_, &k)| k == 1).map(|(&t, _)| t).collect();
    let obs_p = f64s(&npy(&st.join("r2_obs_p.npy")));
    let o = order_int_f64(&tested, &obs_p);
    let o1: Vec<i32> = o.iter().map(|&i| i as i32 + 1).collect();
    assert_eq!(o1, i32s(&npy(&st.join("r3_order.npy"))), "{obj}: order(totals, probs)");
    let sorted: Vec<i32> = o.iter().map(|&i| tested[i]).collect();
    let (lengths, values) = rle_int(&sorted);
    assert_eq!(lengths, i32s(&npy(&st.join("r3_run_lengths.npy"))), "{obj}: run lengths");
    assert_eq!(values, i32s(&npy(&st.join("r3_run_values.npy"))), "{obj}: run values");
    let prob: Vec<f64> = o.iter().map(|&i| obs_p[i]).collect();
    assert_bits(&prob, &f64s(&npy(&st.join("r3_prob_sorted.npy"))), &format!("{obj}: probs[o]"));
    eprintln!("{obj}: R0 holds ({} genes, {} tested, {} runs)", ambient.len(), tested.len(), lengths.len());
}

#[test]
fn r0_on_m27_runs() {
    let base = root().join("data/emptydrops");
    if !base.exists() {
        eprintln!("data/emptydrops absent: skipped");
        return;
    }
    let mut runs: Vec<PathBuf> = fs::read_dir(&base)
        .unwrap()
        .filter_map(|e| e.ok())
        .map(|e| e.path().join("runs/instrumented-portable-c1"))
        .filter(|p| p.join("harness/harness.json").exists())
        .collect();
    runs.sort();
    assert!(!runs.is_empty(), "no instrumented runs with harness output under data/emptydrops");
    for r in &runs {
        check_object(r);
    }
}
