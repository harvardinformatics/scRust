//! Q0 (docs/PLAN.md D5; milestone M19): rcompat's pbinom (through pbeta and TOMS 708's bratio)
//! against R 4.5.3 (validation/R/q0_vectors.R; fixtures in tests/fixtures/rcompat/). Every double
//! must match R's bit for bit, NaN payloads included.

use rcompat::binom::pbinom;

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

/// Bitwise equality of doubles.
fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

const MAX_SHOWN: usize = 20;

fn report(name: &str, n: usize, bad: &[String]) {
    assert!(
        bad.is_empty(),
        "{name}: {} of {n} cases differ from R (first {}):\n{}",
        bad.len(),
        bad.len().min(MAX_SHOWN),
        bad.iter().take(MAX_SHOWN).cloned().collect::<Vec<_>>().join("\n")
    );
}

#[test]
fn pbinom_grid() {
    let rows = fixture("pbinom_grid.tsv");
    let mut bad = Vec::new();
    for row in &rows {
        assert_eq!(row.len(), 6, "pbinom_grid.tsv: {row:?}");
        let (q, size, prob) = (f(&row[0]), f(&row[1]), f(&row[2]));
        let lower_tail = row[3] == "1";
        let log_p = row[4] == "1";
        let want = f(&row[5]);
        let got = pbinom(q, size, prob, lower_tail, log_p);
        if !same(got, want) {
            bad.push(format!(
                "pbinom(q={q:e}, size={size:e}, prob={prob:e} ({}), lower.tail={lower_tail}, log.p={log_p}): \
                 got {got:e} ({:016x}), R {want:e} ({:016x})",
                row[2],
                got.to_bits(),
                want.to_bits()
            ));
        }
    }
    assert_eq!(rows.len(), 11_172, "pbinom_grid.tsv: number of cases");
    report("pbinom_grid.tsv", rows.len(), &bad);
}

#[test]
fn pbinom_cxds() {
    let rows = fixture("pbinom_cxds.tsv");
    let mut bad = Vec::new();
    for row in &rows {
        assert_eq!(row.len(), 5, "pbinom_cxds.tsv: {row:?}");
        let size: f64 = row[1].parse::<u64>().unwrap() as f64;
        let obs: f64 = row[2].parse::<u64>().unwrap() as f64;
        let prb = f(&row[3]);
        let want = f(&row[4]);
        let got = pbinom(obs - 1., size, prb, false, true);
        if !same(got, want) {
            bad.push(format!(
                "{}: pbinom(obs - 1 = {}, size={size}, prb={prb:e} ({}), lower.tail=FALSE, log.p=TRUE): \
                 got {got:e} ({:016x}), R {want:e} ({:016x})",
                row[0],
                obs - 1.,
                row[3],
                got.to_bits(),
                want.to_bits()
            ));
        }
    }
    assert_eq!(rows.len(), 16_785, "pbinom_cxds.tsv: number of cases");
    report("pbinom_cxds.tsv", rows.len(), &bad);
}
