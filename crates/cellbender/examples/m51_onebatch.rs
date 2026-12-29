//! M51's one-batch check on one sample (docs/PLAN.md H5, "Model pieces"; validation/slurm/m51_check.sbatch):
//!
//!     m51_onebatch <sample> <raw_feature_bc_matrix.h5> <onebatch dir> <M48 dump dir> <learning rate>
//!
//! Prints one TSV row per graded quantity (sample, point, quantity, n, ours vs float64, CellBender's
//! float32 vs float64, ours vs CellBender's float32; relative L2) and, on stderr, the exact checks.

use std::path::PathBuf;
use std::time::Instant;

use cellbender::validate;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() != 5 {
        eprintln!("usage: m51_onebatch <sample> <raw.h5> <onebatch dir> <dump dir> <learning rate>");
        std::process::exit(2);
    }
    let sample = &args[0];
    let t = Instant::now();
    let ds = validate::dataset_from_h5(&PathBuf::from(&args[1])).unwrap_or_else(|e| {
        eprintln!("{sample}: {e}");
        std::process::exit(1);
    });
    let ob = PathBuf::from(&args[2]);
    let dump = PathBuf::from(&args[3]);
    let lr: f64 = args[4].parse().expect("learning rate");
    // batches per epoch: numpy's stream as CellBender's loaders draw it (M49)
    let n_batches = {
        let mut rng = cellbender::rng::NumpyRandom::new(validate::RANDOM_SEED);
        let (_, n) = cellbender::loaders::run_stream(ds.analyzed_barcode_inds.len(), ds.empty_barcode_inds.len(), 0.2, 0, &mut rng, |_, _| {});
        n
    };
    let mut exact = vec![validate::check_schedule(&dump, lr, n_batches, 150).expect("schedule")];
    exact.extend(validate::check_first_step(&ds, &ob, lr, n_batches, 150).expect("first step"));
    for c in &exact {
        eprintln!("{}", c.tsv(sample));
    }
    for point in ["initial", "epoch_010", "epoch_150"] {
        let t1 = Instant::now();
        let (graded, exact) = validate::check_onebatch(&ds, &ob, &dump.join("weights"), point).unwrap_or_else(|e| {
            eprintln!("{sample} {point}: {e}");
            std::process::exit(1);
        });
        for gr in &graded {
            println!("{}", gr.tsv(sample));
        }
        for c in &exact {
            eprintln!("{}", c.tsv(sample));
        }
        eprintln!("{sample} {point}: {:.2} s", t1.elapsed().as_secs_f64());
    }
    eprintln!("{sample}: {:.2} s", t.elapsed().as_secs_f64());
}
