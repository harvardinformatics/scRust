//! M51: trains CellBender's model on one sample (docs/PLAN.md H6; validation/slurm/m51_train.sbatch):
//!
//!     m51_train <sample> <raw_feature_bc_matrix.h5> <learning rate> <out dir> [--epochs N] [--seed S] [--threads T] [--blas-threads T]
//!
//! Writes to <out dir>: `train_elbo.npy`, `test_elbo.npy`, `test_epoch.npy`, `lr.npy` (float64), `ambient.npy`
//! (the constrained `chi_ambient`), `cell_probability.npy` (float32, the analysed droplets in
//! `analyzed_barcode_inds` order), `analyzed_barcode_inds.npy`, `epoch_seconds.npy`, and `run.tsv` (sizes, times).
//! Graded against CellBender's floor by `validation/python/m51_grade.py`.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use cellbender::model::{self, Consts};
use cellbender::train::{self, Options};
use cellbender::validate;

fn npy(path: &Path, descr: &str, shape: &[usize], bytes: &[u8]) {
    let shape_s = match shape.len() {
        1 => format!("({},)", shape[0]),
        _ => format!("({})", shape.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(", ")),
    };
    let mut header = format!("{{'descr': '{descr}', 'fortran_order': False, 'shape': {shape_s}, }}");
    let total = 10 + header.len() + 1;
    header.push_str(&" ".repeat((64 - total % 64) % 64));
    header.push('\n');
    let mut f = fs::File::create(path).expect("npy");
    f.write_all(b"\x93NUMPY\x01\x00").unwrap();
    f.write_all(&(header.len() as u16).to_le_bytes()).unwrap();
    f.write_all(header.as_bytes()).unwrap();
    f.write_all(bytes).unwrap();
}

fn f64s(path: &Path, v: &[f64]) {
    npy(path, "<f8", &[v.len()], &v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>());
}

fn f32s(path: &Path, v: &[f32]) {
    npy(path, "<f4", &[v.len()], &v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>());
}

fn i64s(path: &Path, v: &[i64]) {
    npy(path, "<i8", &[v.len()], &v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>());
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 4 {
        eprintln!("usage: m51_train <sample> <raw.h5> <learning rate> <out dir> [--epochs N] [--seed S] [--threads T] [--blas-threads T]");
        std::process::exit(2);
    }
    let sample = &args[0];
    let mut opt = Options { learning_rate: args[2].parse().expect("learning rate"), ..Options::default() };
    let out = PathBuf::from(&args[3]);
    // the products run on the crate's threads, each a single-threaded sgemm
    cellbender::probe::set_blas_threads(1);
    let mut i = 4;
    while i < args.len() {
        match args[i].as_str() {
            "--epochs" => opt.epochs = args[i + 1].parse().unwrap(),
            "--seed" => opt.seed = args[i + 1].parse().unwrap(),
            "--blas-threads" => cellbender::probe::set_blas_threads(args[i + 1].parse().unwrap()),
            "--threads" => {
                let t: usize = args[i + 1].parse().unwrap();
                cellbender::par::set_threads(t);
            }
            a => panic!("unknown argument {a}"),
        }
        i += 2;
    }
    fs::create_dir_all(&out).unwrap();
    let t0 = Instant::now();
    let ds = validate::dataset_from_h5(&PathBuf::from(&args[1])).unwrap_or_else(|e| {
        eprintln!("{sample}: {e}");
        std::process::exit(1);
    });
    let t_ds = t0.elapsed().as_secs_f64();
    let k = Consts::new(&ds.priors, ds.empty_umi_threshold, &ds.chi_bar);
    let init = validate::initial_state(&ds, &k);
    eprintln!("{sample}: {} genes, {} analysed droplets, {} empties; dataset in {t_ds:.1} s", ds.analyzed_gene_inds.len(), ds.analyzed_barcode_inds.len(), ds.empty_barcode_inds.len());
    let t1 = Instant::now();
    let tr = train::train(&ds, &k, init, &opt, |epoch, elbo, secs| {
        eprintln!("{sample}: epoch {epoch:3}  train ELBO {elbo:.4}  {secs:.2} s");
    });
    let t_train = t1.elapsed().as_secs_f64();
    let t2 = Instant::now();
    let p = train::cell_probabilities(&ds, &k, &tr.state, opt.seed);
    let t_lat = t2.elapsed().as_secs_f64();
    f64s(&out.join("train_elbo.npy"), &tr.train_elbo);
    f64s(&out.join("test_elbo.npy"), &tr.test_elbo);
    i64s(&out.join("test_epoch.npy"), &tr.test_epoch.iter().map(|&e| e as i64).collect::<Vec<_>>());
    f64s(&out.join("lr.npy"), &tr.lr_value);
    f64s(&out.join("epoch_seconds.npy"), &tr.epoch_seconds);
    f32s(&out.join("ambient.npy"), &model::chi_ambient(&tr.state));
    f32s(&out.join("cell_probability.npy"), &p);
    i64s(&out.join("analyzed_barcode_inds.npy"), &ds.analyzed_barcode_inds.iter().map(|&v| v as i64).collect::<Vec<_>>());
    let ncell = p.iter().filter(|&&v| v > 0.5).count();
    let run = format!(
        "sample\t{sample}\ngenes\t{}\nanalysed\t{}\nempties\t{}\nbatches_per_epoch\t{}\nepochs\t{}\nseed\t{}\nblas_threads\t{}\nthreads\t{}\ndataset_seconds\t{t_ds:.3}\ntrain_seconds\t{t_train:.3}\nlatents_seconds\t{t_lat:.3}\ncells\t{ncell}\n",
        ds.analyzed_gene_inds.len(),
        ds.analyzed_barcode_inds.len(),
        ds.empty_barcode_inds.len(),
        tr.n_batches,
        opt.epochs,
        opt.seed,
        cellbender::probe::blas_threads(),
        cellbender::par::threads()
    );
    fs::write(out.join("run.tsv"), run).unwrap();
    eprintln!("{sample}: trained in {t_train:.1} s, latents in {t_lat:.1} s; {ncell} cells");
    if cellbender::par::prof::on() {
        // M51_PROFILE=1: the wall time of each stage
        eprint!("{}", cellbender::par::prof::report());
    }
}
