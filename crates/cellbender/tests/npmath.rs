//! M49: `cellbender::npmath` against numpy 1.21.6's float64 `np.log` and `np.exp` in CellBender's
//! image, run on a Sapphire Rapids node (AVX512F), bit for bit.
//!
//! The hard-coded values below were read from that numpy. The `#[ignore]`d test reads the vectors
//! `data/cellbender/m49/npmath/<set>_x.f64` and `<set>_{log,exp}.f64` (raw little-endian float64,
//! made by `validation/python/m49_npmath_vectors.py` in the image, `validation/slurm/m49_vectors.sbatch`) and skips when they are absent:
//!   cargo test --release -p cellbender --test npmath -- --ignored

use cellbender::npmath::{np_exp, np_log};
use std::path::PathBuf;

/// (x, np.log(x), np.exp(x)) as bit patterns, from numpy 1.21.6 in the image
const CASES: &[(u64, u64, u64)] = &[
    (0x3FEE000000000000, 0xBFB08598B59E3A07, 0x40046DC04F4E5338), // 0.9375: the table path
    (0x3FEE000000000002, 0xBFB08598B59E39F5, 0x40046DC04F4E5339), // 0.9375 + 2^-52: glibc's log
    (0x3FF07AE147AE147B, 0x3F9E44A9A3BED66B, 0x40066895344FCDCC), // 1.03
    (0x4000000000000000, 0x3FE62E42FEFA39EF, 0x401D8E64B8D4DDAE), // 2
    (0x4008000000000000, 0x3FF193EA7AAD030B, 0x403415E5BF6FB106), // 3
    (0x0000000000000000, 0xFFF0000000000000, 0x3FF0000000000000), // 0
    (0x8000000000000000, 0xFFF0000000000000, 0x3FF0000000000000), // -0
    (0xBFF0000000000000, 0xFFF8000000000000, 0x3FD78B56362CEF38), // -1
    (0x7FF0000000000000, 0x7FF0000000000000, 0x7FF0000000000000), // inf
    (0xFFF0000000000000, 0xFFF8000000000000, 0x0000000000000000), // -inf
    (0x7FF8000000000000, 0x7FF8000000000000, 0x7FF8000000000000), // nan
    (0xFFF8000000000000, 0x7FF8000000000000, 0x7FF8000000000000), // -nan
    (0x0000000000000001, 0xC0874385446D71C3, 0x3FF0000000000000), // 5e-324
];

#[test]
fn hard_coded_values() {
    for &(x, l, e) in CASES {
        let x = f64::from_bits(x);
        assert_eq!(np_log(x).to_bits(), l, "np_log({x:e})");
        assert_eq!(np_exp(x).to_bits(), e, "np_exp({x:e})");
    }
}

fn read_f64(path: &PathBuf) -> Option<Vec<f64>> {
    let bytes = std::fs::read(path).ok()?;
    assert_eq!(bytes.len() % 8, 0, "{}", path.display());
    Some(bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
}

#[test]
#[ignore = "reads numpy's vectors in data/cellbender/m49/npmath (M49)"]
fn numpy_vectors() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cellbender/m49/npmath");
    let sets: &[(&str, &str, fn(f64) -> f64)] = &[
        ("ints", "log", np_log),
        ("lograndom", "log", np_log),
        ("exprandom", "exp", np_exp),
        ("special", "log", np_log),
        ("special", "exp", np_exp),
    ];
    let mut total_bad = 0usize;
    for &(set, func, port) in sets {
        let (Some(x), Some(want)) = (read_f64(&dir.join(format!("{set}_x.f64"))), read_f64(&dir.join(format!("{set}_{func}.f64")))) else {
            eprintln!("{set}/{func}: numpy's vectors absent in {}: skipped", dir.display());
            continue;
        };
        assert_eq!(x.len(), want.len());
        let mut bad = 0usize;
        for (&xi, &wi) in x.iter().zip(&want) {
            let got = port(xi);
            if got.to_bits() != wi.to_bits() {
                if bad < 10 {
                    eprintln!("{set}/{func}: x = {xi:e} ({:#018x}): numpy {:#018x}, port {:#018x}", xi.to_bits(), wi.to_bits(), got.to_bits());
                }
                bad += 1;
            }
        }
        eprintln!("{set}/{func}: {} values, {bad} mismatches", x.len());
        total_bad += bad;
    }
    assert_eq!(total_bad, 0);
}
