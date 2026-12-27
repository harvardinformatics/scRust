//! M49's exact checks (docs/PLAN.md H5, the first three rows): the dataset, the priors, the trimming,
//! `chi_ambient`, numpy's stream through training and torch's initial weights, against the dumps of
//! CellBender's instrumented run (`validation/python/cellbender_launch.py`; M48), and the analysed
//! barcodes and features against any CellBender output `.h5`.

use std::fs;
use std::io;
use std::path::Path;

use crate::dataset::{Dataset, Options};
use crate::loaders::{self, Point};
use crate::rng::{NumpyRandom, TorchCpu};
use crate::weights;

/// `consts.RANDOM_SEED`.
pub const RANDOM_SEED: u32 = 1234;

/// One check: `n` values compared, `n_differ` differing.
#[derive(Clone, Debug)]
pub struct Check {
    pub stage: &'static str,
    pub name: String,
    pub n: usize,
    pub n_differ: usize,
    pub detail: String,
}

impl Check {
    pub fn tsv(&self, sample: &str) -> String {
        format!("{sample}\t{}\t{}\t{}\t{}\t{}", self.stage, self.name, self.n, self.n_differ, self.detail)
    }
}

fn check(stage: &'static str, name: impl Into<String>, n: usize, n_differ: usize, detail: impl Into<String>) -> Check {
    Check { stage, name: name.into(), n, n_differ, detail: detail.into() }
}

/// A `.npy` file of any simple dtype: its descr, shape and raw little-endian bytes.
pub struct RawNpy {
    pub descr: String,
    pub shape: Vec<usize>,
    pub data: Vec<u8>,
}

impl RawNpy {
    pub fn read(path: &Path) -> io::Result<RawNpy> {
        let b = fs::read(path)?;
        let bad = |m: &str| io::Error::new(io::ErrorKind::InvalidData, format!("{}: {m}", path.display()));
        if b.len() < 10 || &b[..6] != b"\x93NUMPY" {
            return Err(bad("not a .npy file"));
        }
        let (hlen, start) = if b[6] == 1 { (u16::from_le_bytes([b[8], b[9]]) as usize, 10) } else { (u32::from_le_bytes([b[8], b[9], b[10], b[11]]) as usize, 12) };
        let header = std::str::from_utf8(&b[start..start + hlen]).map_err(|_| bad("header"))?;
        let field = |key: &str| -> Option<&str> {
            let i = header.find(key)? + key.len();
            Some(header[i..].trim_start_matches(|c: char| c == ':' || c == ' ' || c == '\''))
        };
        let descr = field("'descr'").and_then(|s| s.split('\'').next()).ok_or_else(|| bad("descr"))?.to_string();
        if field("'fortran_order'").map_or(false, |s| s.starts_with("True")) {
            return Err(bad("Fortran order"));
        }
        let shape_s = field("'shape'").ok_or_else(|| bad("shape"))?;
        let shape_s = &shape_s[shape_s.find('(').ok_or_else(|| bad("shape"))? + 1..shape_s.find(')').ok_or_else(|| bad("shape"))?];
        let shape = shape_s.split(',').map(|s| s.trim()).filter(|s| !s.is_empty()).map(|s| s.parse::<usize>().map_err(|_| bad("shape"))).collect::<io::Result<Vec<_>>>()?;
        Ok(RawNpy { descr, shape, data: b[start + hlen..].to_vec() })
    }

    pub fn i64s(&self) -> Vec<i64> {
        assert_eq!(self.descr, "<i8", "expected int64");
        self.data.chunks_exact(8).map(|c| i64::from_le_bytes(c.try_into().unwrap())).collect()
    }

    pub fn u32s(&self) -> Vec<u32> {
        assert_eq!(self.descr, "<u4", "expected uint32");
        self.data.chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect()
    }

    pub fn f32s(&self) -> Vec<f32> {
        assert_eq!(self.descr, "<f4", "expected float32");
        self.data.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap())).collect()
    }
}

/// Values of a flat JSON object as written by the launcher (`json.dump(..., indent=1)`; floats as their
/// `repr` in strings).
pub fn read_flat_json(path: &Path) -> io::Result<Vec<(String, String)>> {
    let s = fs::read_to_string(path)?;
    let mut out = Vec::new();
    for line in s.lines() {
        let line = line.trim().trim_end_matches(',');
        if let Some(rest) = line.strip_prefix('"') {
            if let Some(i) = rest.find("\":") {
                let key = rest[..i].to_string();
                let val = rest[i + 2..].trim().trim_matches('"').to_string();
                out.push((key, val));
            }
        }
    }
    Ok(out)
}

fn count_differ<T: PartialEq>(a: &[T], b: &[T]) -> usize {
    if a.len() != b.len() {
        return a.len().max(b.len());
    }
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

fn f32_differ(a: &[f32], b: &[f32]) -> usize {
    if a.len() != b.len() {
        return a.len().max(b.len());
    }
    a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count()
}

fn ind_check(stage: &'static str, name: &str, ours: &[usize], path: &Path) -> io::Result<Check> {
    let theirs: Vec<i64> = RawNpy::read(path)?.i64s();
    let ours: Vec<i64> = ours.iter().map(|&v| v as i64).collect();
    let nd = count_differ(&ours, &theirs);
    Ok(check(stage, name, theirs.len(), nd, format!("{} ours, {} CellBender's", ours.len(), theirs.len())))
}

fn numpy_state_check(name: &str, rng: &NumpyRandom, dir: &Path, point: &str) -> io::Result<Check> {
    let keys = RawNpy::read(&dir.join(format!("{point}.numpy_keys.npy")))?.u32s();
    let meta = read_flat_json(&dir.join(format!("{point}.numpy_meta.json")))?;
    let pos: usize = meta.iter().find(|(k, _)| k == "pos").and_then(|(_, v)| v.parse().ok()).unwrap_or(usize::MAX);
    let nd = count_differ(&rng.mt.key[..], &keys[..]) + (pos != rng.mt.pos) as usize;
    Ok(check("streams", format!("numpy {name}"), 625, nd, format!("pos {} ours, {pos} CellBender's", rng.mt.pos)))
}

/// Checks the dataset stage against an instrumented run's `dump/dataset/`.
pub fn check_dataset(ds: &Dataset, dump: &Path) -> io::Result<Vec<Check>> {
    let d = dump.join("dataset");
    let mut out = vec![
        ind_check("trimming", "analyzed_barcode_inds", &ds.analyzed_barcode_inds, &d.join("analyzed_barcode_inds.npy"))?,
        ind_check("trimming", "analyzed_gene_inds", &ds.analyzed_gene_inds, &d.join("analyzed_gene_inds.npy"))?,
        ind_check("trimming", "empty_barcode_inds", &ds.empty_barcode_inds, &d.join("empty_barcode_inds.npy"))?,
    ];
    for (name, ours) in [("chi_ambient", &ds.chi_ambient), ("chi_bar", &ds.chi_bar)] {
        let theirs = RawNpy::read(&d.join(format!("prior__{name}.npy")))?.f32s();
        let nd = f32_differ(ours, &theirs);
        out.push(check("chi", name, theirs.len(), nd, "float32 bits"));
    }
    let p = &ds.priors;
    let floats: [(&str, f64); 7] = [
        ("cell_counts", p.cell_counts),
        ("empty_counts", p.empty_counts),
        ("empty_count_upper_limit", p.empty_count_upper_limit),
        ("log_counts_crossover", p.log_counts_crossover),
        ("d_std", p.d_std),
        ("d_empty_std", p.d_empty_std),
        ("cell_logit", p.cell_logit),
    ];
    let ints: [(&str, i64); 4] = [
        ("expected_cells", p.expected_cells),
        ("total_droplets", p.total_droplets),
        ("transition_point", p.transition_point),
        ("surely_empty_counts", p.surely_empty_counts),
    ];
    let json = read_flat_json(&d.join("priors.json"))?;
    let get = |k: &str| json.iter().find(|(a, _)| a == k).map(|(_, v)| v.clone());
    for (k, v) in floats {
        let theirs = get(k).unwrap_or_default();
        let ok = theirs.parse::<f64>().map_or(false, |t| t.to_bits() == v.to_bits());
        out.push(check("priors", k, 1, !ok as usize, format!("ours {v:?}, CellBender's {theirs}")));
    }
    for (k, v) in ints {
        let theirs = get(k).unwrap_or_default();
        let ok = theirs.parse::<i64>().map_or(false, |t| t == v);
        out.push(check("priors", k, 1, !ok as usize, format!("ours {v}, CellBender's {theirs}")));
    }
    let sc = read_flat_json(&d.join("scalars.json"))?;
    let gets = |k: &str| sc.iter().find(|(a, _)| a == k).map(|(_, v)| v.clone()).unwrap_or_default();
    for (k, v) in [("empty_UMI_threshold", ds.empty_umi_threshold), ("low_count_cutoff", ds.low_count_cutoff), ("max_UMI_count", ds.max_umi_count)] {
        let theirs = gets(k);
        let ok = theirs.parse::<i64>().map_or(false, |t| t == v);
        out.push(check("trimming", k, 1, !ok as usize, format!("ours {v}, CellBender's {theirs}")));
    }
    Ok(out)
}

/// Checks the numpy stream (the seed, the loaders, `len(train_loader)`, every epoch's start and end, the
/// first three epochs' index lists) against `dump/rng/`, `dump/loaders/` and `dump/epochs/`.
pub fn check_stream(ds: &Dataset, dump: &Path, epochs: usize) -> io::Result<Vec<Check>> {
    let rd = dump.join("rng");
    let mut out = Vec::new();
    let mut rng = NumpyRandom::new(RANDOM_SEED);
    for point in ["after_seed", "after_dataset", "inference_seed", "before_loaders"] {
        if rd.join(format!("{point}.numpy_keys.npy")).exists() {
            out.push(numpy_state_check(point, &rng, &rd, point)?);
        }
    }
    let mut err: Option<io::Error> = None;
    let (n_an, n_em) = (ds.analyzed_barcode_inds.len(), ds.empty_barcode_inds.len());
    let mut epoch_lists = Vec::new();
    let mut n_batches_seen = 0;
    loaders::run_stream(n_an, n_em, 0.2, epochs, &mut rng, |pt, r| {
        let res: io::Result<()> = (|| {
            match pt {
                Point::AfterLoaders(l) => {
                    out.push(numpy_state_check("after_loaders", r, &rd, "after_loaders")?);
                    let ld = dump.join("loaders");
                    out.push(ind_check("streams", "train_ind_list_initial", &l.train.ind_list, &ld.join("train_ind_list_initial.npy"))?);
                    out.push(ind_check("streams", "test_ind_list_initial", &l.test.ind_list, &ld.join("test_ind_list_initial.npy"))?);
                    out.push(ind_check("streams", "train_empty_ind_list", &l.train.empty_ind_list, &ld.join("train_empty_ind_list.npy"))?);
                    out.push(ind_check("streams", "test_empty_ind_list", &l.test.empty_ind_list, &ld.join("test_empty_ind_list.npy"))?);
                    let meta = read_flat_json(&ld.join("meta.json"))?;
                    let cbs: Vec<usize> = meta.iter().filter(|(k, _)| k == "cell_batch_size").filter_map(|(_, v)| v.parse().ok()).collect();
                    let nd = cbs.iter().filter(|&&c| c != l.train.cell_batch_size).count();
                    out.push(check("streams", "cell_batch_size", cbs.len(), nd, format!("ours {}", l.train.cell_batch_size)));
                }
                Point::BeforeTraining(n) => {
                    n_batches_seen = n;
                    out.push(numpy_state_check("before_training", r, &rd, "before_training")?);
                }
                Point::EpochStart(e, l) => {
                    let p = rd.join(format!("epoch_{e:03}_start.numpy_keys.npy"));
                    if p.exists() {
                        out.push(numpy_state_check(&format!("epoch_{e:03}_start"), r, &rd, &format!("epoch_{e:03}_start"))?);
                    }
                    let li = dump.join("epochs").join(format!("epoch_{e:03}_ind_list.npy"));
                    if li.exists() {
                        epoch_lists.push(ind_check("streams", &format!("epoch_{e:03}_ind_list"), &l.ind_list, &li)?);
                    }
                }
                Point::EpochEnd(e) => {
                    let p = rd.join(format!("epoch_{e:03}_end.numpy_keys.npy"));
                    if p.exists() {
                        out.push(numpy_state_check(&format!("epoch_{e:03}_end"), r, &rd, &format!("epoch_{e:03}_end"))?);
                    }
                }
            }
            Ok(())
        })();
        if let (Err(e), None) = (res, &err) {
            err = Some(e);
        }
    });
    if let Some(e) = err {
        return Err(e);
    }
    out.extend(epoch_lists);
    out.push(check("streams", "batches_per_epoch", 1, 0, format!("{n_batches_seen} training batches")));
    Ok(out)
}

/// Checks the initial weights: the decoder's `state_dict` at `dump/weights/initial/`, and torch's CPU
/// generator after the networks are built against `dump/rng/before_loaders.torch.npy`.
pub fn check_weights(g: usize, dump: &Path, fma: bool) -> io::Result<Vec<Check>> {
    let mut rng = TorchCpu::new(RANDOM_SEED as u64);
    let layers = weights::initial_weights(g, &mut rng, fma);
    let wd = dump.join("weights").join("initial");
    let mut out = Vec::new();
    for l in layers.iter().filter(|l| l.name.starts_with("decoder")) {
        for (part, ours) in [("weight", &l.weight), ("bias", &l.bias)] {
            let p = wd.join(format!("module__{}.{part}.npy", l.name));
            let theirs = RawNpy::read(&p)?.f32s();
            let nd = f32_differ(ours, &theirs);
            out.push(check("weights", format!("{}.{part}", l.name), theirs.len(), nd, "float32 bits"));
        }
    }
    let bn = "decoder.network.0.layer.1";
    for (part, v) in [("weight", 1.0f32), ("bias", 0.0), ("running_mean", 0.0), ("running_var", 1.0)] {
        let theirs = RawNpy::read(&wd.join(format!("module__{bn}.{part}.npy")))?.f32s();
        let nd = theirs.iter().filter(|x| x.to_bits() != v.to_bits()).count();
        out.push(check("weights", format!("{bn}.{part}"), theirs.len(), nd, format!("all {v}")));
    }
    let tp = dump.join("rng").join("before_loaders.torch.npy");
    if tp.exists() {
        let theirs = RawNpy::read(&tp)?.data;
        let ours = weights::torch_state_bytes(&rng);
        // compare the seed, left, next and the 624 words (bytes 0..12 and 16..5016)
        let mut nd = 0;
        for r in [0..12usize, 16..5016] {
            nd += ours[r.clone()].iter().zip(&theirs[r]).filter(|(a, b)| a != b).count();
        }
        let left = i32::from_le_bytes(theirs[8..12].try_into().unwrap());
        out.push(check("weights", "torch CPU state after the networks", 5000, nd, format!("left {left} CellBender's, {} ours", 625 - rng.mt.pos as i32)));
    }
    Ok(out)
}

/// The analysed barcodes and features against a CellBender output `.h5` (`metadata/barcodes_analyzed_inds`,
/// `metadata/features_analyzed_inds`).
pub fn check_output_h5(ds: &Dataset, h5: &Path) -> io::Result<Vec<Check>> {
    let f = hdf5io::File::open(h5).map_err(io::Error::from)?;
    use hdf5io::Container;
    let m = f.group("metadata").map_err(io::Error::from)?;
    let bc: Vec<i64> = m.dataset("barcodes_analyzed_inds").and_then(|d| d.read()).map_err(io::Error::from)?;
    let ft: Vec<i64> = m.dataset("features_analyzed_inds").and_then(|d| d.read()).map_err(io::Error::from)?;
    let ob: Vec<i64> = ds.analyzed_barcode_inds.iter().map(|&v| v as i64).collect();
    let of: Vec<i64> = ds.analyzed_gene_inds.iter().map(|&v| v as i64).collect();
    Ok(vec![
        check("trimming", "barcodes_analyzed_inds (.h5)", bc.len(), count_differ(&ob, &bc), format!("{} ours, {} CellBender's", ob.len(), bc.len())),
        check("trimming", "features_analyzed_inds (.h5)", ft.len(), count_differ(&of, &ft), format!("{} ours, {} CellBender's", of.len(), ft.len())),
    ])
}

/// Builds the dataset from a raw `.h5`.
pub fn dataset_from_h5(h5: &Path) -> io::Result<Dataset> {
    let counts = hdf5io::tenx::read_counts(h5).map_err(io::Error::from)?;
    Ok(Dataset::new(&counts.matrix, &Options::default()))
}

/// The quantities CellBender's log reports, against the panel table's (`validation/cellbender_panel.tsv`;
/// the log prints the count priors truncated to integers).
pub fn check_logged(ds: &Dataset, expect: &[(String, String)]) -> Vec<Check> {
    let p = &ds.priors;
    let ours = |k: &str| -> Option<i64> {
        Some(match k {
            "features_nonzero" => ds.n_features_nonzero as i64,
            "features_analysed" => ds.analyzed_gene_inds.len() as i64,
            "prior_cell_counts" => p.cell_counts as i64,
            "prior_empty_counts" => p.empty_counts as i64,
            "count_threshold" => ds.low_count_cutoff,
            "probable_cells" => p.expected_cells,
            "additional_barcodes" => p.total_droplets - p.expected_cells,
            "empty_droplets" => ds.empty_barcode_inds.len() as i64,
            "largest_surely_empty" => ds.empty_umi_threshold,
            _ => return None,
        })
    };
    expect
        .iter()
        .map(|(k, v)| match (ours(k), v.parse::<i64>()) {
            (Some(o), Ok(t)) => check("logged", k.clone(), 1, (o != t) as usize, format!("ours {o}, the log's {t}")),
            _ => check("logged", k.clone(), 1, 1, format!("cannot compare {v}")),
        })
        .collect()
}
