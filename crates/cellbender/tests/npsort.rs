//! `cellbender::npsort` against numpy 1.21.6 (milestone M49).
//!
//! The ignored test reads the vectors numpy made in CellBender's image (`data/cellbender/m49/npsort/`,
//! gitignored: `cases.tsv` and, per case, `<name>.in`, `.arg` and `.sort`, raw little-endian) and
//! skips with a message when they are absent. Run it with
//! `cargo test --release -p cellbender --test npsort -- --ignored`.
//! The other tests hold small cases checked against numpy 1.21.6 in the same image.

use cellbender::npsort::{argsort_f64, argsort_i64, sort_f64, sort_i64};
use std::path::PathBuf;

fn read_i64(p: &PathBuf) -> Vec<i64> {
    let b = std::fs::read(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    b.chunks_exact(8).map(|c| i64::from_le_bytes(c.try_into().unwrap())).collect()
}

fn read_f64_bits(p: &PathBuf) -> Vec<u64> {
    let b = std::fs::read(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    b.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect()
}

#[test]
#[ignore = "needs data/cellbender/m49/npsort (numpy's vectors); run with --ignored"]
fn numpy_vectors() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cellbender/m49/npsort");
    let Ok(list) = std::fs::read_to_string(dir.join("cases.tsv")) else {
        eprintln!("skipping: {} has no cases.tsv", dir.display());
        return;
    };
    let (mut n_cases, mut bad_arg, mut bad_sort) = (0usize, Vec::new(), Vec::new());
    for line in list.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (name, dtype, n) = (f[0], f[1], f[2].parse::<usize>().unwrap());
        let arg_np: Vec<usize> = read_i64(&dir.join(format!("{name}.arg"))).into_iter().map(|i| i as usize).collect();
        assert_eq!(arg_np.len(), n, "{name}");
        match dtype {
            "i64" => {
                let v = read_i64(&dir.join(format!("{name}.in")));
                let want = read_i64(&dir.join(format!("{name}.sort")));
                if argsort_i64(&v) != arg_np {
                    bad_arg.push(name.to_string());
                }
                let mut s = v.clone();
                sort_i64(&mut s);
                if s != want {
                    bad_sort.push(name.to_string());
                }
            }
            "f64" => {
                let v: Vec<f64> =
                    read_f64_bits(&dir.join(format!("{name}.in"))).into_iter().map(f64::from_bits).collect();
                let want = read_f64_bits(&dir.join(format!("{name}.sort")));
                if argsort_f64(&v) != arg_np {
                    bad_arg.push(name.to_string());
                }
                let mut s = v.clone();
                sort_f64(&mut s);
                if s.iter().map(|x| x.to_bits()).collect::<Vec<_>>() != want {
                    bad_sort.push(name.to_string());
                }
            }
            _ => panic!("{name}: dtype {dtype}"),
        }
        n_cases += 1;
    }
    eprintln!("{n_cases} cases; argsort mismatches {}, sort mismatches {}", bad_arg.len(), bad_sort.len());
    assert!(n_cases > 0);
    assert!(bad_arg.is_empty() && bad_sort.is_empty(), "argsort: {bad_arg:?}\nsort: {bad_sort:?}");
}

// Small cases from numpy 1.21.6 in CellBender's image (cases of data/cellbender/m49/npsort/).

/// `i64_killer_45`: a median-of-3 killer that reaches the heapsort fallback.
#[test]
fn killer_45_reaches_heapsort() {
    let v: Vec<i64> = vec![
        1, 23, 3, 25, 5, 27, 7, 29, 9, 31, 11, 33, 13, 35, 15, 37, 17, 39, 19, 41, 21, 43, 2, 4, 6, 8, 10, 12, 14,
        16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 0,
    ];
    let arg: Vec<usize> = vec![
        44, 0, 22, 2, 23, 4, 24, 6, 25, 8, 26, 10, 27, 12, 28, 14, 29, 16, 30, 18, 31, 20, 32, 1, 33, 3, 34, 5, 35,
        7, 36, 9, 37, 11, 38, 13, 39, 15, 40, 17, 41, 19, 42, 21, 43,
    ];
    assert_eq!(argsort_i64(&v), arg);
    let mut s = v.clone();
    sort_i64(&mut s);
    assert_eq!(s, (0..45).collect::<Vec<i64>>());
}

/// `i64_n33_r2_1`: two values; partitions, then insertion sorts.
#[test]
fn ties_33() {
    let v: Vec<i64> = vec![
        0, 0, -1, -1, 0, 0, -1, 0, -1, -1, 0, -1, -1, 0, 0, 0, -1, 0, 0, -1, 0, -1, -1, 0, -1, -1, -1, -1, -1, 0, -1,
        -1, 0,
    ];
    let arg: Vec<usize> = vec![
        16, 22, 31, 24, 25, 12, 11, 26, 21, 9, 27, 6, 28, 3, 2, 30, 8, 19, 29, 23, 0, 18, 17, 15, 14, 13, 10, 7, 5, 4,
        1, 20, 32,
    ];
    assert_eq!(argsort_i64(&v), arg);
}

/// `i64_n20_r3_0`: 20 elements, one partition (n - 1 > SMALL_QUICKSORT), which reorders ties.
#[test]
fn ties_20() {
    let v: Vec<i64> = vec![2, 0, 2, 2, 0, 1, 2, 0, 2, 1, 1, 1, 2, 2, 1, 2, 0, 1, 0, 1];
    let arg: Vec<usize> = vec![1, 16, 4, 7, 18, 9, 17, 14, 11, 10, 19, 5, 6, 12, 13, 15, 3, 2, 8, 0];
    assert_eq!(argsort_i64(&v), arg);
}

/// `f64_n20_spec_0`: NaNs with two payloads, -0.0 and 0.0, infinities; the bits of `np.sort`.
#[test]
fn specials_20() {
    let bits: [u64; 20] = [
        9221120237041090560, 0, 9221120237041090561, 9218868437227405312, 4602678819172646912, 4607182418800017408,
        4602678819172646912, 9221120237041090561, 13830554455654793216, 9218868437227405312, 9223372036854775808, 0,
        0, 9221120237041090561, 9223372036854775808, 9221120237041090560, 4602678819172646912, 4602678819172646912,
        9221120237041090560, 18442240474082181120,
    ];
    let v: Vec<f64> = bits.iter().map(|&b| f64::from_bits(b)).collect();
    let arg: Vec<usize> = vec![19, 8, 1, 14, 12, 10, 11, 17, 16, 4, 6, 5, 9, 3, 13, 7, 15, 2, 18, 0];
    assert_eq!(argsort_f64(&v), arg);
    let sorted: [u64; 20] = [
        0xfff0000000000000, 0xbff0000000000000, 0x0, 0x8000000000000000, 0x0, 0x8000000000000000, 0x0,
        0x3fe0000000000000, 0x3fe0000000000000, 0x3fe0000000000000, 0x3fe0000000000000, 0x3ff0000000000000,
        0x7ff0000000000000, 0x7ff0000000000000, 0x7ff8000000000001, 0x7ff8000000000001, 0x7ff8000000000000,
        0x7ff8000000000001, 0x7ff8000000000000, 0x7ff8000000000000,
    ];
    let mut s = v.clone();
    sort_f64(&mut s);
    assert_eq!(s.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), sorted);
}
