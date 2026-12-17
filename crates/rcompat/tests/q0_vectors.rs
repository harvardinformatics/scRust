//! Q0 (docs/PLAN.md D5; milestone M19): rcompat's additions for scDblFinder against vectors from R 4.5.3
//! (validation/R/q0_vectors.R) and from libstdc++ as the installed xgboost uses it
//! (validation/cxx/q0_std_vectors.cc), fixtures in tests/fixtures/rcompat/. Bit for bit; no BLAS.

use rcompat::as_numeric;
use rcompat::cxx::{bernoulli, fixed, fixed17, generate_canonical, Mt19937};
use rcompat::exponential::rexp;
use rcompat::poisson::RPois;
use rcompat::rng::RRng;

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
    if s == "-" {
        Vec::new()
    } else {
        s.split(',').map(f).collect()
    }
}

/// Integers written by R with "%.0f".
fn il(s: &str) -> Vec<f64> {
    s.split(',').map(|v| v.parse::<f64>().unwrap()).collect()
}

fn assert_same_vec(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    for (i, (&g, &w)) in got.iter().zip(want).enumerate() {
        assert!(g.to_bits() == w.to_bits(), "{what}[{i}]: got {g:e} ({:016x}), want {w:e} ({:016x})",
                g.to_bits(), w.to_bits());
    }
}

fn runif_n(rng: &mut RRng, n: usize) -> Vec<f64> {
    (0..n).map(|_| rng.unif_rand()).collect()
}

/// rpois.tsv's rows run in file order with one state, as in R's process.
#[test]
fn rpois_against_r() {
    let mut pois = RPois::new();
    let mut n_draws = 0;
    for row in fixture("rpois.tsv") {
        let seed: i32 = row[1].parse().unwrap();
        let mus = fl(&row[2]);
        let want = il(&row[3]);
        let mut rng = RRng::new(seed);
        let what = format!("{} seed {seed}, {} means (first {:e})", row[0], mus.len(), mus[0]);
        let got = match row[0].as_str() {
            "single" => pois.rpois(&mut rng, 200, &mus),
            "mixed" => pois.rpois(&mut rng, mus.len(), &mus),
            k => panic!("unknown kind {k}"),
        };
        assert_same_vec(&got, &want, &what);
        assert_same_vec(&runif_n(&mut rng, 3), &fl(&row[4]), &format!("{what}: next uniforms"));
        n_draws += got.len();
    }
    assert!(n_draws > 50_000);
}

#[test]
fn rexp_against_r() {
    for row in fixture("rexp.tsv") {
        let seed: i32 = row[0].parse().unwrap();
        let want = fl(&row[1]);
        let mut rng = RRng::new(seed);
        let what = format!("set.seed({seed}); rexp({})", want.len());
        assert_same_vec(&rexp(&mut rng, want.len(), 1.0), &want, &what);
        assert_same_vec(&runif_n(&mut rng, 3), &fl(&row[2]), &format!("{what}: next uniforms"));
    }
}

fn mt_for(seed: &str) -> Mt19937 {
    if seed == "default" {
        Mt19937::default_seeded()
    } else {
        Mt19937::new(seed.parse().unwrap())
    }
}

#[test]
fn mt19937_against_libstdcxx() {
    for row in fixture("cxx_mt19937.tsv") {
        let mut g = mt_for(&row[0]);
        let want: Vec<u32> = row[1].split(',').map(|v| v.parse().unwrap()).collect();
        let got: Vec<u32> = (0..want.len()).map(|_| g.next_u32()).collect();
        assert_eq!(got, want, "mt19937({})", row[0]);
        g.discard(1_000_000);
        assert_eq!(g.next_u32(), row[2].parse::<u32>().unwrap(), "mt19937({}) after discard", row[0]);
    }
}

#[test]
fn generate_canonical_against_libstdcxx() {
    for row in fixture("cxx_canonical.tsv") {
        let mut g = mt_for(&row[0]);
        let want = fl(&row[1]);
        let got: Vec<f64> = (0..want.len()).map(|_| generate_canonical(&mut g)).collect();
        assert_same_vec(&got, &want, &format!("generate_canonical(mt19937({}))", row[0]));
        assert_eq!(g.next_u32(), row[2].parse::<u32>().unwrap());
    }
}

#[test]
fn bernoulli_against_libstdcxx() {
    for row in fixture("cxx_bernoulli.tsv") {
        let mut g = mt_for(&row[0]);
        let p = f(&row[1]);
        let got: String = (0..row[2].len()).map(|_| if bernoulli(&mut g, p) { '1' } else { '0' }).collect();
        assert_eq!(got, row[2], "bernoulli({p}) on mt19937({})", row[0]);
        assert_eq!(g.next_u32(), row[3].parse::<u32>().unwrap());
    }
}

#[test]
fn fixed17_against_libstdcxx() {
    let rows = fixture("cxx_fixed17.tsv");
    let mut bad = Vec::new();
    for row in &rows {
        let x = f(&row[0]);
        let got = fixed17(x);
        if got != row[1] {
            bad.push(format!("{} ({x:e}): got {got}, want {}", row[0], row[1]));
        }
    }
    assert!(bad.is_empty(), "{} of {}: {:?}", bad.len(), rows.len(), &bad[..bad.len().min(20)]);
    for row in fixture("cxx_fixed_prec.tsv") {
        let (x, p) = (f(&row[0]), row[1].parse::<usize>().unwrap());
        assert_eq!(fixed(x, p), row[2], "fixed({x:e}, {p})");
    }
}

/// R parses xgboost's strings with as.numeric(): the whole chain, the double to C++'s string to R's double.
#[test]
fn fixed17_parse_against_r() {
    let cxx: Vec<Vec<String>> = fixture("cxx_fixed17.tsv");
    let parsed = fixture("fixed17_parse.tsv");
    assert_eq!(cxx.len(), parsed.len());
    for (c, p) in cxx.iter().zip(&parsed) {
        assert_eq!(c[1], p[0]);
        let want = f(&p[1]);
        let got = as_numeric(&fixed17(f(&c[0])));
        assert!(got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan()),
                "as.numeric(\"{}\"): got {got:e}, R gives {want:e}", p[0]);
    }
}
