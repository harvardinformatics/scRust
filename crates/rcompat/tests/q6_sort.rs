//! Q6's primitive (docs/PLAN.md D3; milestone M22): `rcompat::cxx::sort_by` against libstdc++'s
//! `std::sort` (and `heap_sort_by` against its `std::partial_sort(first, last, last)`) on xgboost's column
//! entries, from the R env's g++ (validation/cxx/q6_std_sort.cc; tests/fixtures/rcompat/cxx_sort.tsv).

use rcompat::cxx::{heap_sort_by, sort_by, Mt19937};

#[derive(Clone, Copy)]
struct Entry {
    index: u32,
    fvalue: f32,
}

// validation/cxx/q6_std_sort.cc's `value`
fn value(kind: u32, i: u32, n: u32, g: &mut Mt19937) -> f32 {
    match kind {
        0 => (g.next_u32() % 2) as f32,
        1 => (g.next_u32() % 4) as f32,
        2 => (g.next_u32() % 50) as f32,
        3 => (g.next_u32() >> 8) as f32 / 16777216.0f32,
        4 => (i / 7) as f32,
        5 => ((n - i) / 3) as f32,
        6 => 1.0,
        7 => {
            let h = n / 2;
            (if i < h { i } else { n - i }) as f32
        }
        8 => {
            let k = n / 2;
            if i < k {
                (if i % 2 == 0 { i + 1 } else { k + i }) as f32
            } else {
                (2 * (i - k + 1)) as f32
            }
        }
        _ => 0.0,
    }
}

#[test]
fn std_sort_vectors() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/fixtures/rcompat/cxx_sort.tsv");
    let text = String::from_utf8(scio::tenx::read_maybe_gz(std::path::Path::new(path)).unwrap()).unwrap();
    let mut cases = 0;
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.starts_with("case")) {
        let c: Vec<&str> = line.split('\t').collect();
        let (algo, kind, n, seed): (u32, u32, u32, u32) =
            (c[1].parse().unwrap(), c[2].parse().unwrap(), c[3].parse().unwrap(), c[4].parse().unwrap());
        let mut g = Mt19937::new(seed);
        let mut v: Vec<Entry> = (0..n).map(|i| Entry { index: i, fvalue: value(kind, i, n, &mut g) }).collect();
        let less = |a: &Entry, b: &Entry| a.fvalue < b.fvalue;
        if algo == 0 {
            sort_by(&mut v, less);
        } else {
            heap_sort_by(&mut v, less);
        }
        let mut h: u64 = 1469598103934665603;
        for e in &v {
            for b in 0..4 {
                h ^= ((e.index >> (8 * b)) & 0xff) as u64;
                h = h.wrapping_mul(1099511628211);
            }
        }
        assert_eq!(format!("{h:016x}"), c[5], "case {}: algo {algo} kind {kind} n {n}", c[0]);
        if n <= 64 {
            let order: Vec<String> = v.iter().map(|e| e.index.to_string()).collect();
            assert_eq!(order.join(","), c.get(6).copied().unwrap_or(""), "case {}", c[0]);
        }
        cases += 1;
    }
    assert_eq!(cases, 2 * 9 * 16);
}
