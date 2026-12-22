//! Cell Ranger's `.h5` against its Matrix Market directory (M48), and CellBender's output read
//! back. These read the workflow's files and M48's runs, which CI does not have: they skip there.
//!
//! The ignored test reads every input of the panel (`validation/cellbender_panel.tsv`) against the
//! `raw_feature_bc_matrix/` directory beside it; it runs through `validation/slurm/m48_h5.sbatch`.

use hdf5io::{Container, Cset, Dtype, File, Object, StrPad};
use scio::Counts;
use std::path::{Path, PathBuf};

const PIPE: &str = "/n/holylfs05/LABS/informatics/Lab/projects/afreedman/scRNAseq_preprocessing/scRNAseq-preprocessing";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The `.h5` and the directory beside it hold the same counts, barcodes and features.
fn same_as_dir(h5: &Path) {
    let dir = h5.with_file_name("raw_feature_bc_matrix");
    let a = hdf5io::tenx::read_counts(h5).unwrap();
    let b = Counts::read(&dir).unwrap();
    assert_eq!(a.matrix.nrow, b.matrix.nrow, "{}", h5.display());
    assert_eq!(a.matrix.ncol, b.matrix.ncol, "{}", h5.display());
    assert!(a.barcodes == b.barcodes, "{}: barcodes differ", h5.display());
    assert!(a.feature_lines == b.feature_lines, "{}: features differ", h5.display());
    assert!(a.matrix.p == b.matrix.p && a.matrix.i == b.matrix.i, "{}: the sparsity pattern differs", h5.display());
    assert!(a.matrix.x.iter().map(|x| x.to_bits()).eq(b.matrix.x.iter().map(|x| x.to_bits())), "{}: the counts differ", h5.display());
}

#[test]
fn test_sample_h5_equals_its_directory() {
    let h5 = Path::new(PIPE).join("testdata/raw_feature_bc_matrix.h5");
    if !h5.exists() {
        eprintln!("skipped: {} is absent", h5.display());
        return;
    }
    same_as_dir(&h5);
    let c = hdf5io::tenx::read_counts(&h5).unwrap();
    assert_eq!((c.matrix.nrow, c.matrix.ncol, c.matrix.nnz()), (2000, 20000, 71578));
    let f = File::open(&h5).unwrap();
    let d = f.dataset("matrix/barcodes").unwrap();
    // rhdf5 wrote it: null-padded, not null-terminated
    assert_eq!(d.dtype().unwrap(), Dtype::Str { size: Some(18), cset: Cset::Ascii, pad: StrPad::NullPad });
    assert_eq!(d.storage().unwrap().0, Some(vec![20000]));
}

#[test]
#[ignore = "reads the 30 panel inputs; run through validation/slurm/m48_h5.sbatch"]
fn panel_h5_equals_directories() {
    let panel = root().join("validation/cellbender_panel.tsv");
    let text = std::fs::read_to_string(&panel).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = header.iter().position(|&h| h == "input").unwrap();
    let mut n = 0;
    for line in lines {
        let h5 = PathBuf::from(line.split('\t').nth(col).unwrap());
        same_as_dir(&h5);
        eprintln!("same: {}", h5.display());
        n += 1;
    }
    assert_eq!(n, 30);
}

#[test]
fn cellbender_output_reads_back() {
    let run = root().join("data/cellbender/m48/runs/test/prod");
    let out = run.join("cellbender_test_filtered.h5");
    if !out.exists() {
        eprintln!("skipped: {} is absent", out.display());
        return;
    }
    let f = File::open(&out).unwrap();
    assert_eq!(f.members().unwrap(), vec!["droplet_latents", "global_latents", "matrix", "metadata"]);
    assert_eq!(f.attr_strings("CLASS").unwrap(), vec!["GROUP"]);
    let c = hdf5io::tenx::read_counts(&out).unwrap();
    assert_eq!(c.matrix.nrow, 2000);
    let bcs: Vec<String> = std::fs::read_to_string(run.join("cellbender_test_cell_barcodes.csv")).unwrap().lines().map(String::from).collect();
    assert_eq!(c.barcodes, bcs);
    let p = f.dataset("droplet_latents/cell_probability").unwrap();
    assert_eq!(p.attr_info("TITLE").unwrap(), (Dtype::Str { size: Some(1), cset: Cset::Ascii, pad: StrPad::NullTerm }, None));
    let prob: Vec<f64> = p.read().unwrap();
    assert_eq!(prob.len() as u64, p.shape().unwrap()[0]);
    assert!(prob.iter().all(|&x| (0.0..=1.0).contains(&x)));
}
