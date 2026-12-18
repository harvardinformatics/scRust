//! S3 and the outputs on tier T from the committed fixtures (docs/PLAN.md G5; milestone M44; in CI too):
//! `tests/fixtures/soupx/<run>/` holds the filtered counts, the base labels, R's soup profile and R's files of
//! the direct and the forceAccept runs (production profile; SoupX uses no BLAS). From those, [`soupx::run::run`]
//! must give every table byte for byte, and the unrounded and rounded counts whose doubles' SHA-256 the
//! reference recorded (`summary.json`'s `unrounded.x_sha256`, `rounded.x_sha256`), with R's stream after the
//! rounding. The streamed soup profile is checked against the raw matrices on the cluster (s12_runs.rs).

use std::path::{Path, PathBuf};

use scio::counts::Counts;
use soupx::estimate::Params;
use soupx::output;
use soupx::profile::SoupProfile;
use soupx::run::{run, Rho, RunParams};

fn fx(run_name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/soupx").join(run_name)
}

fn doubles_sha256(x: &[f64]) -> String {
    let mut b = Vec::with_capacity(x.len() * 8);
    for v in x {
        b.extend_from_slice(&v.to_le_bytes());
    }
    scio::sha256::hex(&b)
}

fn rng_digest(seed: &[i32]) -> String {
    let s: Vec<String> = seed.iter().map(|v| v.to_string()).collect();
    scio::sha256::hex(s.join(",").as_bytes())
}

fn json_after(text: &str, section: &str, key: &str) -> String {
    let a = text.find(&format!("\"{section}\": {{")).unwrap_or_else(|| panic!("no {section}"));
    let k = format!("\"{key}\": \"");
    let b = a + text[a..].find(&k).unwrap() + k.len();
    text[b..b + text[b..].find('"').unwrap()].to_string()
}

pub fn inputs(run_name: &str) -> (Counts, SoupProfile, Vec<String>) {
    let d = fx(run_name);
    let counts = Counts::read(&d.join("filtered")).unwrap();
    let soup_text = scio::tenx::read_text(&d.join("reference/soup_profile.tsv")).unwrap();
    let (mut est, mut cnt) = (Vec::new(), Vec::new());
    for l in soup_text.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        est.push(f[2].parse().unwrap());
        cnt.push(f[3].parse().unwrap());
    }
    let soup = SoupProfile { est, counts: cnt, droplets: 0, total: f64::NAN, raw_droplets: 0 };
    let labels = scio::tenx::read_text(&d.join("labels.tsv")).unwrap();
    let lab: std::collections::HashMap<&str, &str> = labels.lines().skip(1).map(|l| {
        let mut f = l.split('\t');
        (f.next().unwrap(), f.next().unwrap())
    }).collect();
    let clusters = counts.barcodes.iter().map(|b| lab[b.as_str()].to_string()).collect();
    (counts, soup, clusters)
}

#[test]
fn s3_tier_t_fixtures() {
    for run_name in ["tenx_test", "emptydrops_test"] {
        let (counts, soup, clusters) = inputs(run_name);
        for (kind, p) in [
            ("reference", RunParams::workflow()),
            ("reference_force", RunParams { rho: Rho::Auto(Params { contamination_range: (0.6, 0.8), ..Params::default() }), ..RunParams::workflow() }),
        ] {
            let d = fx(run_name).join(kind);
            let res = run(&counts, soup.clone(), clusters.clone(), &p).unwrap();
            for (name, text) in output::tables(&res) {
                let want = scio::tenx::read_text(&d.join(name)).unwrap();
                assert!(text == want, "{run_name} {kind}: {name} differs from R's");
            }
            let sj = scio::tenx::read_text(&d.join("summary.json")).unwrap();
            assert_eq!(doubles_sha256(&res.adjusted.unrounded.x), json_after(&sj, "unrounded", "x_sha256"), "{run_name} {kind}: the unrounded counts");
            assert_eq!(doubles_sha256(&res.corrected.x), json_after(&sj, "rounded", "x_sha256"), "{run_name} {kind}: the rounded counts");
            assert_eq!(rng_digest(&res.random_seed), json_after(&sj, "rng", "after_rounding_sha256"), "{run_name} {kind}: .Random.seed after the rounding");
            assert_eq!((res.corrected.p.clone(), res.corrected.i.clone()), (counts.matrix.p.clone(), counts.matrix.i.clone()), "{run_name}: toc's stored pattern");
        }
    }
}
