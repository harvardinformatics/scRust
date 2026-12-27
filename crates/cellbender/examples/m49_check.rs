//! M49's checks on one sample (docs/PLAN.md H5; validation/slurm/m49_check.sbatch):
//!
//!     m49_check <sample> <raw_feature_bc_matrix.h5> [--dump <dir>] [--h5 <cellbender output .h5>]... [--expect key=value]...
//!
//! With `--dump` (an instrumented run's `dump/`): the dataset, the priors, the trimming, `chi_ambient`,
//! numpy's stream through 150 epochs and the initial weights. With `--h5`: the analysed barcodes and
//! features against that output. With `--expect`: the logged quantities (`validate::check_logged`). Prints one TSV row per check: sample, stage, check, n, n_differ, detail.

use std::path::PathBuf;
use std::time::Instant;

use cellbender::validate;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("usage: m49_check <sample> <raw.h5> [--dump <dir>] [--h5 <out.h5>]...");
        std::process::exit(2);
    }
    let sample = &args[0];
    let raw = PathBuf::from(&args[1]);
    let mut dump: Option<PathBuf> = None;
    let mut h5s = Vec::new();
    let mut expect: Vec<(String, String)> = Vec::new();
    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "--dump" => dump = Some(PathBuf::from(&args[i + 1])),
            "--h5" => h5s.push(PathBuf::from(&args[i + 1])),
            "--expect" => {
                let (k, v) = args[i + 1].split_once('=').unwrap_or(("", ""));
                expect.push((k.to_string(), v.to_string()));
            }
            a => {
                eprintln!("unknown argument {a}");
                std::process::exit(2);
            }
        }
        i += 2;
    }
    let t = Instant::now();
    let ds = validate::dataset_from_h5(&raw).unwrap_or_else(|e| {
        eprintln!("{sample}: {e}");
        std::process::exit(1);
    });
    eprintln!("{sample}: dataset in {:.2} s", t.elapsed().as_secs_f64());
    let mut checks = Vec::new();
    let mut run = |r: std::io::Result<Vec<validate::Check>>| match r {
        Ok(c) => checks.extend(c),
        Err(e) => {
            eprintln!("{sample}: {e}");
            std::process::exit(1);
        }
    };
    if let Some(d) = &dump {
        run(validate::check_dataset(&ds, d));
        run(validate::check_stream(&ds, d, 150));
        let g = ds.analyzed_gene_inds.len();
        let fma = validate::check_weights(g, d, true);
        let plain = validate::check_weights(g, d, false);
        // report the rounding that matches (CellBender's torch build decides it); both if neither does
        let ok = |r: &std::io::Result<Vec<validate::Check>>| r.as_ref().map_or(false, |c| c.iter().all(|c| c.n_differ == 0));
        if ok(&plain) {
            run(plain.map(|v| v.into_iter().map(|mut c| { c.detail = format!("{}; x * (to - from) + from rounded twice", c.detail); c }).collect()));
        } else if ok(&fma) {
            run(fma.map(|v| v.into_iter().map(|mut c| { c.detail = format!("{}; x * (to - from) + from fused", c.detail); c }).collect()));
        } else {
            run(plain);
            run(fma);
        }
    }
    for h in &h5s {
        run(validate::check_output_h5(&ds, h));
    }
    checks.extend(validate::check_logged(&ds, &expect));
    for c in &checks {
        println!("{}", c.tsv(sample));
    }
    let bad = checks.iter().filter(|c| c.n_differ > 0).count();
    eprintln!("{sample}: {} checks, {bad} differing, {:.2} s", checks.len(), t.elapsed().as_secs_f64());
}
