//! R0 (docs/PLAN.md E5; milestone M28): rcompat's additions for emptyDrops against vectors from R 4.5.3 with
//! dqrng 0.3.2 (validation/R/r0_vectors.R) and from the headers DropletUtils 1.30.0 was compiled against,
//! dqrng 0.3.2's pcg32 and convert_seed and BH 1.90.0-1's Boost.Random (validation/cxx/r0_boost_vectors.cc),
//! fixtures in tests/fixtures/rcompat/. Bit for bit, engine calls counted; no BLAS.

use rcompat::boost::{uniform_01, uniform_int, DiscreteDistribution, Engine32};
use rcompat::dqrng::{convert_seed_u64, generate_seed_vectors};
use rcompat::findinterval::{find_interval, FindIntervalOptions};
use rcompat::order::{order_int_f64, NA_INTEGER};
use rcompat::padjust::p_adjust_bh;
use rcompat::pcg::Pcg32;
use rcompat::rle::{rle_f64, rle_int};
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
    if s == "-" { Vec::new() } else { s.split(',').map(f).collect() }
}

/// Integers, "NA" as `NA_integer_`.
fn il(s: &str) -> Vec<i32> {
    if s == "-" {
        Vec::new()
    } else {
        s.split(',').map(|v| if v == "NA" { NA_INTEGER } else { v.parse().unwrap() }).collect()
    }
}

fn ul(s: &str) -> Vec<u32> {
    if s == "-" { Vec::new() } else { s.split(',').map(|v| v.parse().unwrap()).collect() }
}

fn assert_bits(got: &[f64], want: &[f64], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: length");
    for (i, (&g, &w)) in got.iter().zip(want).enumerate() {
        assert!(g.to_bits() == w.to_bits(), "{what}[{i}]: got {g:e} ({:016x}), want {w:e} ({:016x})",
                g.to_bits(), w.to_bits());
    }
}

/// pcg32 behind a call counter.
struct Counting(Pcg32, u64);
impl Engine32 for Counting {
    fn next_u32(&mut self) -> u32 {
        self.1 += 1;
        self.0.next_u32()
    }
}

fn engine(words: &str, stream: &str) -> Counting {
    Counting(Pcg32::from_r(&il(words), stream.parse().unwrap()).unwrap(), 0)
}

#[test]
fn seed_vectors_against_r() {
    for row in fixture("r0_seed_vectors.tsv") {
        let seed: i32 = row[0].parse().unwrap();
        let (nseeds, nwords): (usize, usize) = (row[1].parse().unwrap(), row[2].parse().unwrap());
        let mut rng = RRng::new(seed);
        let got: Vec<i32> = generate_seed_vectors(&mut rng, nseeds, nwords).concat();
        assert_eq!(got, il(&row[3]), "generateSeedVectors({nseeds}, {nwords}) after set.seed({seed})");
        assert_eq!(rng.random_seed(), il(&row[4]), ".Random.seed after, seed {seed}");
        let next: Vec<f64> = (0..3).map(|_| rng.unif_rand()).collect();
        assert_bits(&next, &fl(&row[5]), &format!("uniforms after, seed {seed}"));
    }
}

#[test]
fn convert_seed_against_dqrng() {
    for row in fixture("r0_convert_seed.tsv") {
        let got = convert_seed_u64(&il(&row[0]));
        if row[1] == "error" {
            assert!(got.is_err(), "convert_seed({}) should fail", row[0]);
        } else {
            assert_eq!(got, Ok(row[1].parse::<u64>().unwrap()), "convert_seed({})", row[0]);
        }
    }
}

#[test]
fn pcg32_against_dqrng() {
    for row in fixture("r0_pcg32.tsv") {
        let mut g = engine(&row[0], &row[1]);
        let got: Vec<u32> = (0..1000).map(|_| g.next_u32()).collect();
        assert_eq!(got, ul(&row[2]), "pcg32({}, stream {})", row[0], row[1]);
    }
}

#[test]
fn uniform_int_against_boost() {
    for row in fixture("r0_uniform_int.tsv") {
        let mut g = engine(&row[0], &row[1]);
        let (lo, hi): (i32, i32) = (row[2].parse().unwrap(), row[3].parse().unwrap());
        let got: Vec<i32> = (0..1000).map(|_| uniform_int(&mut g, lo, hi)).collect();
        assert_eq!(got, il(&row[4]), "uniform_int({lo}, {hi})");
        assert_eq!(g.1, row[5].parse::<u64>().unwrap(), "uniform_int({lo}, {hi}): engine calls");
    }
}

#[test]
fn uniform_01_against_boost() {
    for row in fixture("r0_uniform_01.tsv") {
        let mut g = engine(&row[0], &row[1]);
        let got: Vec<f64> = (0..1000).map(|_| uniform_01(&mut g)).collect();
        assert_bits(&got, &fl(&row[2]), "uniform_01");
        assert_eq!(g.1, row[3].parse::<u64>().unwrap(), "uniform_01: engine calls");
    }
}

#[test]
fn alias_table_against_boost() {
    for row in fixture("r0_alias.tsv") {
        let case = &row[0];
        let d = DiscreteDistribution::new(&fl(&row[1]));
        let (p, a): (Vec<f64>, Vec<i32>) = d.table().iter().cloned().unzip();
        assert_bits(&p, &fl(&row[2]), &format!("{case}: probabilities"));
        assert_eq!(a, il(&row[3]), "{case}: aliases");
        let mut g = engine(&row[4], &row[5]);
        let draws: Vec<i32> = (0..2000).map(|_| d.sample(&mut g)).collect();
        assert_eq!(draws, il(&row[6]), "{case}: draws");
        assert_eq!(g.1, row[7].parse::<u64>().unwrap(), "{case}: engine calls");
    }
}

#[test]
fn p_adjust_bh_against_r() {
    for row in fixture("r0_p_adjust.tsv") {
        assert_bits(&p_adjust_bh(&fl(&row[1])), &fl(&row[2]), &format!("p.adjust BH, {}", row[0]));
    }
}

#[test]
fn find_interval_against_r() {
    for row in fixture("r0_find_interval.tsv") {
        let b = |k: usize| row[k] == "1";
        let opt = FindIntervalOptions { rightmost_closed: b(1), all_inside: b(2), left_open: b(3), check_sorted: b(4),
                                        check_na: b(5) };
        let got = find_interval(&fl(&row[7]), &fl(&row[6]), opt);
        let what = format!("findInterval {} rc={} ai={} lo={} cs={} na={}", row[0], row[1], row[2], row[3], row[4], row[5]);
        if row[8] == "error" {
            assert!(got.is_err(), "{what}: should fail");
        } else {
            assert_eq!(got.unwrap(), il(&row[8]), "{what}");
        }
    }
}

#[test]
fn rle_against_r() {
    for row in fixture("r0_rle.tsv") {
        if row[0] == "int" {
            let (l, v) = rle_int(&il(&row[2]));
            assert_eq!(l, il(&row[3]), "rle {} lengths", row[1]);
            assert_eq!(v, il(&row[4]), "rle {} values", row[1]);
        } else {
            let (l, v) = rle_f64(&fl(&row[2]));
            assert_eq!(l, il(&row[3]), "rle {} lengths", row[1]);
            assert_bits(&v, &fl(&row[4]), &format!("rle {} values", row[1]));
        }
    }
}

#[test]
fn order2_against_r() {
    for row in fixture("r0_order2.tsv") {
        let got: Vec<i32> = order_int_f64(&il(&row[1]), &fl(&row[2])).iter().map(|&i| i as i32 + 1).collect();
        assert_eq!(got, il(&row[3]), "order(a, b), {}", row[0]);
    }
}
