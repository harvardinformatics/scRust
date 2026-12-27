//! M50's checks on one sample (docs/PLAN.md H5, the "Estimator" row; validation/slurm/m50_check.sbatch):
//!
//!     m50_check <sample> <raw_feature_bc_matrix.h5> <run dir> <work dir> [--dump <dir>] [--cells <dir>]
//!
//! From CellBender's posterior in `<run dir>` (`cellbender_<sample>_posterior.h5`, and its training's
//! global parameters and learning curve from `cellbender_<sample>.h5`): the estimator, the two count
//! `.h5` files, the posterior file, the metrics, the cell barcodes and the count data out, written
//! to `<work dir>` and compared with the run's own files (`validate::check_outputs`). With `--dump`
//! (an instrumented run's `dump/`): the noise targets against the dumped ones. With `--cells`: `cells/`
//! against the workflow's `cellbendercells` matrix. Prints one TSV row per check: sample, stage,
//! check, n, n_differ, detail.

use std::path::PathBuf;
use std::time::Instant;

use cellbender::validate::{self, RunFiles};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 4 {
        eprintln!("usage: m50_check <sample> <raw.h5> <run dir> <work dir> [--dump <dir>] [--cells <dir>]");
        std::process::exit(2);
    }
    let sample = &args[0];
    let raw = PathBuf::from(&args[1]);
    let run = PathBuf::from(&args[2]);
    let work = PathBuf::from(&args[3]);
    let mut dump: Option<PathBuf> = None;
    let mut cells: Option<PathBuf> = None;
    let mut i = 4;
    while i + 1 < args.len() {
        match args[i].as_str() {
            "--dump" => dump = Some(PathBuf::from(&args[i + 1])),
            "--cells" => cells = Some(PathBuf::from(&args[i + 1])),
            a => {
                eprintln!("unknown argument {a}");
                std::process::exit(2);
            }
        }
        i += 2;
    }
    let base = sample.rsplit(':').next().unwrap();
    let f = |suffix: &str| run.join(format!("cellbender_{base}{suffix}"));
    let (posterior, full, filtered, metrics, cell_barcodes) = (f("_posterior.h5"), f(".h5"), f("_filtered.h5"), f("_metrics.csv"), f("_cell_barcodes.csv"));
    let files = RunFiles { posterior: &posterior, full: &full, filtered: &filtered, metrics: &metrics, cell_barcodes: &cell_barcodes };
    let t = Instant::now();
    match validate::check_outputs(&raw, &files, dump.as_deref(), cells.as_deref(), &work) {
        Ok(checks) => {
            for c in &checks {
                println!("{}", c.tsv(sample));
            }
            eprintln!("{sample}: {} checks, {} differing, {:.1} s", checks.len(), checks.iter().filter(|c| c.n_differ > 0).count(), t.elapsed().as_secs_f64());
        }
        Err(e) => {
            println!("{sample}\terror\tcheck_outputs\t1\t1\t{e}");
            eprintln!("{sample}: {e}");
        }
    }
}
