//! P4, the speed probe (docs/PLAN.md Part H, M48): times the step of `cellbender::probe` on a
//! sample's own counts at its own sizes and prints one TSV row per thread count.
//!
//!     p4 <sample> <raw_feature_bc_matrix.h5> <genes analysed> <droplets analysed> <empties>
//!        <steps> <threads,...>
//!
//! The sizes are the production log's (`validation/cellbender_panel.tsv`: features_analysed,
//! probable_cells + additional_barcodes, empty_droplets). The genes are the G with the most counts,
//! the droplets the N with the most, and the empties the next ones by count, as CellBender's
//! trimming orders them; a batch takes its rows in turn from these.
//!
//! Columns: sample, threads (the probe's own), blas_threads (OpenBLAS's), G, B, batches per epoch, steps timed, seconds per step (all; products;
//! elementwise; Adam), the products' Gflop/s, the projected seconds per epoch, and whether sgemm gave
//! the same bits with these threads as with one.

use cellbender::probe::{self, Probe, Shape, StepTimes};
use std::env;

fn main() {
    let a: Vec<String> = env::args().collect();
    if a.len() != 8 {
        eprintln!("usage: p4 <sample> <h5> <genes> <analysed> <empties> <steps> <threads,...>");
        std::process::exit(2);
    }
    let (sample, h5) = (&a[1], &a[2]);
    let g: usize = a[3].parse().unwrap();
    let n: usize = a[4].parse().unwrap();
    let n_empty: usize = a[5].parse().unwrap();
    let steps: usize = a[6].parse().unwrap();
    let threads: Vec<usize> = a[7].split(',').map(|t| t.parse().unwrap()).collect();

    let c = hdf5io::tenx::read_counts(h5).unwrap();
    let m = &c.matrix;
    // genes by total count, droplets by count
    let mut gene_tot = vec![0.0f64; m.nrow];
    let mut drop_tot = vec![0.0f64; m.ncol];
    for j in 0..m.ncol {
        let (rows, xs) = m.col(j);
        for (&r, &x) in rows.iter().zip(xs) {
            gene_tot[r as usize] += x;
            drop_tot[j] += x;
        }
    }
    let mut genes: Vec<usize> = (0..m.nrow).collect();
    genes.sort_by(|&x, &y| gene_tot[y].total_cmp(&gene_tot[x]).then(x.cmp(&y)));
    genes.truncate(g.min(m.nrow));
    let g = genes.len();
    let mut slot = vec![usize::MAX; m.nrow];
    for (k, &r) in genes.iter().enumerate() {
        slot[r] = k;
    }
    let mut drops: Vec<usize> = (0..m.ncol).collect();
    drops.sort_by(|&x, &y| drop_tot[y].total_cmp(&drop_tot[x]).then(x.cmp(&y)));
    let cells = &drops[..n.min(drops.len())];
    let empties = &drops[n.min(drops.len())..(n + n_empty).min(drops.len())];

    let shape = Shape::of(g, n);
    let batch = Shape::cell_rows(n);
    let dense = |k: usize| -> Vec<f32> {
        let mut x = vec![0.0f32; shape.b * g];
        for r in 0..shape.b {
            let j = if r < batch { cells[(k * batch + r) % cells.len()] } else { empties[(k * shape.b + r) % empties.len().max(1)] };
            let (rows, xs) = m.col(j);
            for (&i, &v) in rows.iter().zip(xs) {
                if slot[i as usize] != usize::MAX {
                    x[r * g + slot[i as usize]] = v as f32;
                }
            }
        }
        x
    };
    let batches: Vec<Vec<f32>> = (0..4).map(dense).collect();

    println!("sample\tthreads\tblas_threads\tG\tB\tbatches\tsteps\ts_step\ts_gemm\ts_elementwise\ts_adam\tgemm_gflops\ts_epoch\tsgemm_threads_identical\tcorename");
    // P4_BLAS_THREADS, when set, fixes OpenBLAS's threads and leaves the list to the probe's own
    // (the elementwise work and Adam): the two pools share the job's cores
    let blas_fixed: Option<usize> = env::var("P4_BLAS_THREADS").ok().map(|v| v.parse().unwrap());
    for &th in &threads {
        let bt = blas_fixed.unwrap_or(th);
        probe::set_blas_threads(bt);
        let mut p = Probe::new(shape, th);
        let mut warm = StepTimes::default();
        p.step(&batches[0], &mut warm);
        let mut t = StepTimes::default();
        for k in 0..steps {
            p.step(&batches[k % batches.len()], &mut t);
        }
        let s = t.steps as f64;
        let same = probe::sgemm_threads_identical(shape, bt);
        println!(
            "{sample}\t{th}\t{bt}\t{g}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.1}\t{:.2}\t{}\t{}",
            shape.b,
            shape.batches,
            t.steps,
            t.per_step(),
            t.gemm / s,
            t.elementwise / s,
            t.adam / s,
            shape.gemm_flops() / (t.gemm / s) / 1e9,
            t.per_step() * shape.batches as f64,
            same,
            rcompat::blas::corename()
        );
    }
}
