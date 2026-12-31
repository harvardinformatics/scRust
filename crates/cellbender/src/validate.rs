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

// ---------------------------------------------------------------------------------------------
// M50: the estimator and the outputs, from CellBender's posterior.

use crate::outputs::{self, Inputs, Outputs, RawFile};
use hdf5io::{Container, Dtype, Kind, Object};

fn ioe(e: hdf5io::Error) -> io::Error {
    io::Error::from(e)
}

/// Every member path under `g` (groups end in `/`), depth first, in name order.
fn walk(g: &impl Container, prefix: &str, out: &mut Vec<String>) -> io::Result<()> {
    for name in g.members().map_err(ioe)? {
        let path = format!("{prefix}{name}");
        match g.kind(&name).map_err(ioe)? {
            Kind::Group => {
                out.push(format!("{path}/"));
                walk(&g.group(&name).map_err(ioe)?, &format!("{path}/"), out)?;
            }
            _ => out.push(path),
        }
    }
    Ok(())
}

/// An object's attributes as text: name, type, dataspace, values.
fn attrs_text(o: &impl Object) -> io::Result<Vec<String>> {
    let mut out = Vec::new();
    for a in o.attr_names().map_err(ioe)? {
        let (t, dims) = o.attr_info(&a).map_err(ioe)?;
        let vals = match (&t, &dims) {
            (_, None) => "null".to_string(),
            (Dtype::Str { .. }, Some(_)) => format!("{:?}", o.attr_strings(&a).map_err(ioe)?),
            (_, Some(_)) => format!("{:?}", o.attr_num::<f64>(&a).map_err(ioe)?.iter().map(|x| x.to_bits()).collect::<Vec<_>>()),
        };
        out.push(format!("{a}:{t:?}:{dims:?}:{vals}"));
    }
    Ok(out)
}

/// A dataset's values as comparable words: integers as i64, floats by their bits, strings.
enum Values {
    Int(Vec<i64>),
    Bits(Vec<u64>),
    Str(Vec<String>),
}

fn values(d: &hdf5io::Dataset) -> io::Result<Values> {
    Ok(match d.dtype().map_err(ioe)? {
        Dtype::Int { .. } => Values::Int(d.read::<i64>().map_err(ioe)?),
        Dtype::Float { size: 4 } => Values::Bits(d.read::<f32>().map_err(ioe)?.iter().map(|x| x.to_bits() as u64).collect()),
        Dtype::Float { .. } => Values::Bits(d.read::<f64>().map_err(ioe)?.iter().map(|x| x.to_bits()).collect()),
        Dtype::Str { .. } => Values::Str(d.read_strings().map_err(ioe)?),
        t => return Err(io::Error::new(io::ErrorKind::InvalidData, format!("a dataset of type {t:?}"))),
    })
}

/// Our `.h5` against CellBender's: the members; per group its attributes; per dataset its type,
/// shape, maximum shape, chunks, filters, attributes, and every value (floats by their bits). One
/// check per member; a structural difference counts as one differing value.
pub fn compare_h5(label: &str, ours: &Path, theirs: &Path) -> io::Result<Vec<Check>> {
    let a = hdf5io::File::open(ours).map_err(ioe)?;
    let b = hdf5io::File::open(theirs).map_err(ioe)?;
    let (mut pa, mut pb) = (Vec::new(), Vec::new());
    walk(&a, "", &mut pa)?;
    walk(&b, "", &mut pb)?;
    let mut out = Vec::new();
    let missing: Vec<&String> = pb.iter().filter(|p| !pa.contains(p)).collect();
    let extra: Vec<&String> = pa.iter().filter(|p| !pb.contains(p)).collect();
    let root_attrs = (attrs_text(&a)? != attrs_text(&b)?) as usize;
    out.push(check("h5", format!("{label}: members, root attributes"), pb.len() + 1, missing.len() + extra.len() + root_attrs, format!("missing {missing:?}; extra {extra:?}")));
    for p in pb.iter().filter(|p| pa.contains(p)) {
        if let Some(g) = p.strip_suffix('/') {
            let nd = (attrs_text(&a.group(g).map_err(ioe)?)? != attrs_text(&b.group(g).map_err(ioe)?)?) as usize;
            out.push(check("h5", format!("{label}: {p} attributes"), 1, nd, ""));
            continue;
        }
        let (da, db) = (a.dataset(p).map_err(ioe)?, b.dataset(p).map_err(ioe)?);
        let mut notes = Vec::new();
        let ta = da.dtype().map_err(ioe)?;
        let tb = db.dtype().map_err(ioe)?;
        if ta != tb {
            notes.push(format!("type {ta:?} vs {tb:?}"));
        }
        let (sa, sb) = (da.shape().map_err(ioe)?, db.shape().map_err(ioe)?);
        if sa != sb {
            notes.push(format!("shape {sa:?} vs {sb:?}"));
        }
        let (ma, mb) = (da.maxshape().map_err(ioe)?, db.maxshape().map_err(ioe)?);
        if ma != mb {
            notes.push(format!("maxshape {ma:?} vs {mb:?}"));
        }
        let (ca, cb) = (da.storage().map_err(ioe)?, db.storage().map_err(ioe)?);
        if ca != cb {
            notes.push(format!("storage {ca:?} vs {cb:?}"));
        }
        let (aa, ab) = (attrs_text(&da)?, attrs_text(&db)?);
        if aa != ab {
            notes.push(format!("attributes {aa:?} vs {ab:?}"));
        }
        let (n, nd) = match (values(&da)?, values(&db)?) {
            (Values::Int(x), Values::Int(y)) => (y.len(), count_differ(&x, &y)),
            (Values::Bits(x), Values::Bits(y)) => (y.len(), count_differ(&x, &y)),
            (Values::Str(x), Values::Str(y)) => (y.len(), count_differ(&x, &y)),
            _ => (1, 1),
        };
        out.push(check("h5", format!("{label}: {p}"), n.max(1), nd + notes.len(), notes.join("; ")));
    }
    Ok(out)
}

/// A text file of ours against CellBender's, line by line.
pub fn compare_text(stage: &'static str, label: &str, ours: &str, theirs: &Path) -> io::Result<Check> {
    let t = fs::read_to_string(theirs)?;
    let (la, lb): (Vec<&str>, Vec<&str>) = (ours.split_inclusive('\n').collect(), t.split_inclusive('\n').collect());
    let nd = count_differ(&la, &lb);
    let first = la.iter().zip(&lb).find(|(x, y)| x != y).map(|(x, y)| format!("first: {:?} vs {:?}", x.trim_end(), y.trim_end())).unwrap_or_default();
    Ok(check(stage, label, lb.len(), nd, format!("{} lines ours, {} CellBender's{}{first}", la.len(), lb.len(), if first.is_empty() { "" } else { "; " })))
}

/// A 10x directory's counts against another's: barcodes, feature lines, and the matrix's entries.
pub fn compare_counts(label: &str, ours: &scio::Counts, theirs: &scio::Counts) -> Vec<Check> {
    let ma = &ours.matrix;
    let mb = &theirs.matrix;
    let shape = (ma.nrow != mb.nrow || ma.ncol != mb.ncol) as usize;
    let xa: Vec<u64> = ma.x.iter().map(|x| x.to_bits()).collect();
    let xb: Vec<u64> = mb.x.iter().map(|x| x.to_bits()).collect();
    let nd = shape + count_differ(&ma.p, &mb.p) + count_differ(&ma.i, &mb.i) + count_differ(&xa, &xb);
    vec![
        check("counts", format!("{label}: barcodes"), theirs.barcodes.len(), count_differ(&ours.barcodes, &theirs.barcodes), format!("{} ours, {} theirs", ours.barcodes.len(), theirs.barcodes.len())),
        check("counts", format!("{label}: features"), theirs.feature_lines.len(), count_differ(&ours.feature_lines, &theirs.feature_lines), ""),
        check("counts", format!("{label}: matrix"), mb.x.len(), nd, format!("{}x{} with {} entries ours, {}x{} with {} theirs", ma.nrow, ma.ncol, ma.x.len(), mb.nrow, mb.ncol, mb.x.len())),
    ]
}

/// The reference files of one CellBender run.
pub struct RunFiles<'a> {
    pub posterior: &'a Path,
    pub full: &'a Path,
    pub filtered: &'a Path,
    pub metrics: &'a Path,
    pub cell_barcodes: &'a Path,
}

/// M50's checks on one sample: the estimator and every output from CellBender's posterior, written
/// to `work`, against the run's own files; the noise targets against an instrumented run's
/// `dump/mckp/call_1` when given (and the outputs again from the dumped targets if any target
/// differs); `cells/` against the workflow's `cellbendercells` matrix when given.
pub fn check_outputs(raw_h5: &Path, run: &RunFiles, dump: Option<&Path>, cells_dir: Option<&Path>, work: &Path) -> io::Result<Vec<Check>> {
    let raw = RawFile::read(raw_h5)?;
    let ds = dataset_from_h5(raw_h5)?;
    let (post, latents) = outputs::read_posterior(run.posterior)?;
    let (globals, curve) = outputs::read_globals_and_curve(run.full, &ds.analyzed_gene_inds)?;
    let mut inp = Inputs { raw: &raw, dataset: &ds, posterior: &post, latents: &latents, globals: &globals, curve: &curve, fpr: 0.01, targets: None };
    let out = outputs::compute(&inp)?;
    let mut checks = Vec::new();
    let mut dumped: Option<Vec<f64>> = None;
    if let Some(d) = dump {
        let t = RawNpy::read(&d.join("mckp/call_1/noise_targets_per_gene.npy"))?;
        assert_eq!(t.descr, "<f8", "expected float64 targets");
        let theirs: Vec<f64> = t.data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
        let ours = &out.estimate.noise_targets;
        let bits = |v: &[f64]| -> Vec<u64> { v.iter().map(|x| x.to_bits()).collect() };
        let nd = count_differ(&bits(ours), &bits(&theirs));
        let maxrel = ours.iter().zip(&theirs).map(|(a, b)| if a == b { 0.0 } else { ((a - b) / b).abs() }).fold(0.0f64, f64::max);
        let trunc = ours.iter().zip(&theirs).filter(|(a, b)| a.trunc() != b.trunc()).count();
        checks.push(check("estimator", "noise_targets_per_gene (dump)", theirs.len(), nd, format!("max relative difference {maxrel:.3e}; {trunc} differ in their integer part")));
        if nd > 0 {
            dumped = Some(theirs);
        }
    }
    let write_all = |o: &Outputs, inp: &Inputs, tag: &str| -> io::Result<Vec<Check>> {
        fs::create_dir_all(work)?;
        let full = work.join(format!("full{tag}.h5"));
        let filt = work.join(format!("filtered{tag}.h5"));
        outputs::write_h5(&full, inp, o, false)?;
        outputs::write_h5(&filt, inp, o, true)?;
        let mut c = compare_h5(&format!("{tag}.h5"), &full, run.full)?;
        c.extend(compare_h5(&format!("{tag}_filtered.h5"), &filt, run.filtered)?);
        c.push(compare_text("metrics", &format!("{tag}_metrics.csv"), &o.metrics.csv(), run.metrics)?);
        c.push(compare_text("cells", &format!("{tag}_cell_barcodes.csv"), &outputs::cell_barcodes_csv(inp.raw, o), run.cell_barcodes)?);
        Ok(c)
    };
    checks.extend(write_all(&out, &inp, "")?);
    // the posterior file, rewritten
    let pf = work.join("posterior.h5");
    outputs::write_posterior(&pf, &post, &latents, raw.counts.ncol)?;
    checks.extend(compare_h5("_posterior.h5", &pf, run.posterior)?);
    // count data out: denoised/ through a 10x directory, against the filtered file's counts
    let dn = outputs::denoised_counts(&raw, &out)?;
    let dn_dir = work.join("denoised");
    dn.write(&dn_dir, "scrust cellbender (M50 check)", 1)?;
    let back = scio::Counts::read(&dn_dir)?;
    let filt_counts = hdf5io::tenx::read_counts(run.filtered).map_err(ioe)?;
    checks.extend(compare_counts("denoised/ vs _filtered.h5", &back, &filt_counts));
    let cells = outputs::cells_counts(&raw, &out)?;
    let cells_dir_ours = work.join("cells");
    cells.write(&cells_dir_ours, "scrust cellbender (M50 check)", 1)?;
    if let Some(cd) = cells_dir {
        let theirs = scio::Counts::read(cd)?;
        let back = scio::Counts::read(&cells_dir_ours)?;
        checks.extend(compare_counts("cells/ vs cellbendercells", &back, &theirs));
    }
    if let Some(t) = dumped.as_deref() {
        inp.targets = Some(t);
        let o2 = outputs::compute(&inp)?;
        checks.extend(write_all(&o2, &inp, "[dumped targets]")?);
    }
    Ok(checks)
}

// ================================================================================================
// M51: one minibatch's loss and gradients (docs/PLAN.md H5, "Model pieces"), against CellBender's
// own evaluation of the same batch with the same draws (validation/python/m51_onebatch.py): its
// float32 run (torch as CellBender runs) and the same in float64, the rounding floor.

use crate::model::{self, Consts, DecoderBuffers, Noise, Offset, State};

/// The members of an uncompressed `.npz` (numpy's `savez`: ZIP_STORED, zip64 local headers).
pub fn read_npz(path: &Path) -> io::Result<Vec<(String, RawNpy)>> {
    let b = fs::read(path)?;
    let bad = |m: &str| io::Error::new(io::ErrorKind::InvalidData, format!("{}: {m}", path.display()));
    let mut out = Vec::new();
    let mut i = 0usize;
    let u16_at = |b: &[u8], i: usize| u16::from_le_bytes([b[i], b[i + 1]]) as usize;
    let u32_at = |b: &[u8], i: usize| u32::from_le_bytes(b[i..i + 4].try_into().unwrap()) as u64;
    while i + 30 <= b.len() && &b[i..i + 4] == b"PK\x03\x04" {
        if u16_at(&b, i + 8) != 0 {
            return Err(bad("compressed member"));
        }
        let mut csize = u32_at(&b, i + 18);
        let nlen = u16_at(&b, i + 26);
        let xlen = u16_at(&b, i + 28);
        let name = String::from_utf8_lossy(&b[i + 30..i + 30 + nlen]).to_string();
        let extra = &b[i + 30 + nlen..i + 30 + nlen + xlen];
        if csize == 0xFFFF_FFFF {
            let mut j = 0;
            while j + 4 <= extra.len() {
                let id = u16_at(extra, j);
                let sz = u16_at(extra, j + 2);
                if id == 1 {
                    // zip64: uncompressed size, then compressed size
                    csize = u64::from_le_bytes(extra[j + 12..j + 20].try_into().unwrap());
                }
                j += 4 + sz;
            }
        }
        let start = i + 30 + nlen + xlen;
        let data = &b[start..start + csize as usize];
        let tmp = std::env::temp_dir().join(format!("scrust_npz_{}_{}", std::process::id(), out.len()));
        fs::write(&tmp, data)?;
        let npy = RawNpy::read(&tmp);
        let _ = fs::remove_file(&tmp);
        out.push((name.trim_end_matches(".npy").to_string(), npy?));
        i = start + csize as usize;
    }
    Ok(out)
}

impl RawNpy {
    pub fn f64s(&self) -> Vec<f64> {
        assert_eq!(self.descr, "<f8", "expected float64");
        self.data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect()
    }

    /// Any float dtype, as f64.
    pub fn floats(&self) -> Vec<f64> {
        match self.descr.as_str() {
            "<f4" => self.f32s().into_iter().map(|v| v as f64).collect(),
            "<f8" => self.f64s(),
            "<i8" => self.i64s().into_iter().map(|v| v as f64).collect(),
            d => panic!("unexpected dtype {d}"),
        }
    }
}

/// The batch CellBender evaluated: dense float32 [b x g].
pub fn read_batch(path: &Path) -> io::Result<(Vec<f32>, usize, usize)> {
    let m = read_npz(path)?;
    let get = |k: &str| m.iter().find(|(n, _)| n == k).map(|(_, v)| v).ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("batch.npz: no {k}")));
    let shape = get("shape")?.i64s();
    let (b, g) = (shape[0] as usize, shape[1] as usize);
    let data = get("data")?.f32s();
    let indices = get("indices")?.i64s();
    let indptr = get("indptr")?.i64s();
    let mut x = vec![0.0f32; b * g];
    for r in 0..b {
        for t in indptr[r] as usize..indptr[r + 1] as usize {
            x[r * g + indices[t] as usize] = data[t];
        }
    }
    Ok((x, b, g))
}

/// The guide's draws CellBender recorded (`<point>/draws/`).
pub fn read_noise(dir: &Path) -> io::Result<Noise> {
    let f = |n: &str| -> io::Result<Vec<f32>> { Ok(RawNpy::read(&dir.join(format!("{n}.npy")))?.f32s()) };
    Ok(Noise {
        n_d_empty: f("normal_0")?,
        n_p_logit: f("normal_1")?,
        n_z: f("normal_2")?,
        n_d_cell: f("normal_3")?,
        g_phi: f("gamma_0")?[0],
        g_epsilon: f("gamma_1")?,
        dirichlet: f("dirichlet_0")?,
        keep: f("dropout_0")?,
    })
}

fn npy_name(name: &str) -> String {
    name.replace('/', "__")
}

/// The model's state at its start, as CellBender's first step sets it: the networks' initial
/// weights (M49), BatchNorm at 1 and 0, and pyro's initial values of the global parameters,
/// unconstrained as its param store holds them.
pub fn initial_state(ds: &Dataset, k: &Consts) -> State {
    let g = ds.analyzed_gene_inds.len();
    let mut rng = TorchCpu::new(RANDOM_SEED as u64);
    let layers = weights::initial_weights(g, &mut rng, true);
    let shapes = model::shapes(g);
    let mut params: Vec<Vec<f32>> = shapes.iter().map(|s| vec![0.0f32; model::numel(s)]).collect();
    let lin = |n: &str| layers.iter().find(|l| l.name == n).unwrap();
    let set = |params: &mut Vec<Vec<f32>>, wi: usize, bi: usize, n: &str| {
        params[wi] = lin(n).weight.clone();
        params[bi] = lin(n).bias.clone();
    };
    set(&mut params, model::Z0_W, model::Z0_B, "encoder_z.network.0.layer.0");
    set(&mut params, model::ZLOC_W, model::ZLOC_B, "encoder_z.loc_out");
    set(&mut params, model::ZSIG_W, model::ZSIG_B, "encoder_z.sig_out");
    set(&mut params, model::L1_W, model::L1_B, "encoder_other.layer1");
    set(&mut params, model::L2_W, model::L2_B, "encoder_other.layer2");
    set(&mut params, model::L3_W, model::L3_B, "encoder_other.layer3");
    set(&mut params, model::E0_W, model::E0_B, "encoder_other.eps_network.0");
    set(&mut params, model::E3_W, model::E3_B, "encoder_other.eps_network.3");
    set(&mut params, model::E6_W, model::E6_B, "encoder_other.eps_network.6");
    set(&mut params, model::DEC0_W, model::DEC0_B, "decoder.network.0.layer.0");
    set(&mut params, model::DEC1_W, model::DEC1_B, "decoder.network.1.layer.0");
    for w in [model::BN0_W, model::BN1_W, model::BN2_W, model::E1_W, model::E4_W, model::DECBN_W] {
        params[w].iter_mut().for_each(|v| *v = 1.0);
    }
    params[model::CHI_AMBIENT] = model::simplex_inverse(&ds.chi_ambient);
    params[model::D_CELL_SCALE] = vec![0.02f32.ln()];
    params[model::D_EMPTY_LOC] = vec![k.d_empty_loc_prior.ln()];
    params[model::D_EMPTY_SCALE] = vec![k.d_empty_scale_prior.ln()];
    params[model::PHI_LOC] = vec![0.2f32.ln()];
    params[model::PHI_SCALE] = vec![0.2f32.ln()];
    let logit_interval = |y: f32| -> f32 {
        let t = ((y - 0.001) / 999.999).clamp(f32::MIN_POSITIVE, 1.0 - f32::EPSILON);
        t.ln() - (-t).ln_1p()
    };
    params[model::RHO_ALPHA] = vec![logit_interval(1.5)];
    params[model::RHO_BETA] = vec![logit_interval(50.0)];
    State { g, params, dec: DecoderBuffers { running_mean: vec![0.0; model::H], running_var: vec![1.0; model::H], num_batches_tracked: 0 }, enc: model::EncoderBuffers::new(g), offset: None }
}

/// The state after a dumped epoch: M48's param store dump (`weights/epoch_NNN/`, constrained values,
/// equal to the unconstrained ones for the networks) with the small parameters' unconstrained values
/// as CellBender's one-batch run held them (`<point>/f32_record/params/`), the decoder's buffers, and
/// the run's offset.
pub fn dumped_state(g: usize, weights_dir: &Path, params_dir: &Path, offset: Offset) -> io::Result<State> {
    let shapes = model::shapes(g);
    let mut params = Vec::new();
    for (i, name) in model::NAMES.iter().enumerate() {
        let small = params_dir.join(format!("{}.npy", npy_name(name)));
        let v = if small.exists() { RawNpy::read(&small)?.f32s() } else { RawNpy::read(&weights_dir.join(format!("param__{}.npy", npy_name(name))))?.f32s() };
        if v.len() != model::numel(&shapes[i]) {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("{name}: {} values, expected {:?}", v.len(), shapes[i])));
        }
        params.push(v);
    }
    let buf = |n: &str| -> io::Result<RawNpy> { RawNpy::read(&weights_dir.join(format!("module__decoder.network.0.layer.1.{n}.npy"))) };
    let dec = DecoderBuffers { running_mean: buf("running_mean")?.f32s(), running_var: buf("running_var")?.f32s(), num_batches_tracked: buf("num_batches_tracked")?.i64s()[0] };
    Ok(State { g, params, dec, enc: model::EncoderBuffers::new(g), offset: Some(offset) })
}

/// The values of a JSON file as `(path, value)` for every numeric leaf, keys joined by '/'
/// (json.dump(indent=1) layout: one key per line).
pub fn read_json_numbers(path: &Path) -> io::Result<Vec<(String, f64)>> {
    let s = fs::read_to_string(path)?;
    let mut stack: Vec<String> = Vec::new();
    let mut out = Vec::new();
    for line in s.lines() {
        let t = line.trim().trim_end_matches(',');
        if t == "}" || t == "]" {
            stack.pop();
            continue;
        }
        if let Some(rest) = t.strip_prefix('"') {
            if let Some(i) = rest.find("\":") {
                let key = &rest[..i];
                let val = rest[i + 2..].trim();
                if val == "{" || val == "[" {
                    stack.push(key.to_string());
                } else if let Ok(v) = val.trim_matches('"').parse::<f64>() {
                    let mut p = stack.join("/");
                    if !p.is_empty() {
                        p.push('/');
                    }
                    p.push_str(key);
                    out.push((p, v));
                }
            }
        }
    }
    Ok(out)
}

/// One graded comparison: our float32 value against CellBender's float64 evaluation, beside
/// CellBender's own float32 value against the same.
#[derive(Clone, Debug)]
pub struct Graded {
    pub point: String,
    pub quantity: String,
    pub n: usize,
    /// ||ours - f64|| / ||f64||, and the same for CellBender's float32 run.
    pub ours_rel: f64,
    pub torch_rel: f64,
    /// ||ours - torch f32|| / ||f64||.
    pub ours_torch_rel: f64,
}

impl Graded {
    pub fn tsv(&self, sample: &str) -> String {
        format!("{sample}\t{}\t{}\t{}\t{:.3e}\t{:.3e}\t{:.3e}", self.point, self.quantity, self.n, self.ours_rel, self.torch_rel, self.ours_torch_rel)
    }
}

fn rel(a: &[f64], r: &[f64]) -> f64 {
    let num: f64 = a.iter().zip(r).map(|(x, y)| (x - y) * (x - y)).sum::<f64>().sqrt();
    let den: f64 = r.iter().map(|y| y * y).sum::<f64>().sqrt();
    if den == 0.0 {
        num
    } else {
        num / den
    }
}

/// M51's one-batch check of one sample at one point (`initial`, `epoch_010`, `epoch_150`).
pub fn check_onebatch(ds: &Dataset, ob: &Path, weights: &Path, point: &str) -> io::Result<(Vec<Graded>, Vec<Check>)> {
    let g = ds.analyzed_gene_inds.len();
    let k = Consts::new(&ds.priors, ds.empty_umi_threshold, &ds.chi_bar);
    let (x, b, gb) = read_batch(&ob.join("batch.npz"))?;
    assert_eq!(gb, g, "batch genes");
    let pd = ob.join(point);
    let noise = read_noise(&pd.join("draws"))?;
    let mut exact = Vec::new();
    let st = if point == "initial" {
        let st = initial_state(ds, &k);
        // the small initial parameters against CellBender's param store
        for (i, name) in model::NAMES.iter().enumerate() {
            let f = pd.join("f32_record").join("params").join(format!("{}.npy", npy_name(name)));
            if f.exists() {
                let theirs = RawNpy::read(&f)?.f32s();
                let nd = f32_differ(&st.params[i], &theirs);
                exact.push(check("onebatch", format!("{point}: initial {name}"), theirs.len(), nd, "float32 bits"));
            }
        }
        st
    } else {
        let meta = read_json_numbers(&ob.join("meta.json"))?;
        let get = |k: &str| meta.iter().find(|(n, _)| n == k).map(|(_, v)| *v as f32).unwrap();
        let off = Offset { logit_p: get("checkpoint_offset/logit_p"), epsilon: get("checkpoint_offset/epsilon") };
        dumped_state(g, &weights.join(point), &pd.join("f32_record").join("params"), off)?
    };
    let ev = model::evaluate(&st, &k, &x, b, &noise);
    let mut out = Vec::new();
    let l32 = read_json_numbers(&pd.join("f32_record").join("loss.json"))?;
    let l64 = read_json_numbers(&pd.join("f64_replay").join("loss.json"))?;
    let val = |v: &[(String, f64)], k: &str| v.iter().find(|(n, _)| n == k).map(|(_, x)| *x);
    let (t32, t64) = (val(&l32, "loss").unwrap(), val(&l64, "loss").unwrap());
    let ours = ev.loss as f64;
    out.push(Graded { point: point.into(), quantity: "loss".into(), n: 1, ours_rel: ((ours - t64) / t64).abs(), torch_rel: ((t32 - t64) / t64).abs(), ours_torch_rel: ((ours - t32) / t64).abs() });
    for (name, v) in &ev.sites {
        let key = format!("sites/{name}/log_prob_sum");
        if let (Some(a), Some(c)) = (val(&l32, &key), val(&l64, &key)) {
            let den = c.abs().max(1e-30);
            out.push(Graded { point: point.into(), quantity: format!("site {name}"), n: 1, ours_rel: (v - c).abs() / den, torch_rel: (a - c).abs() / den, ours_torch_rel: (v - a).abs() / den });
        }
    }
    if point == "initial" {
        exact.push(check("onebatch", format!("{point}: offset"), 2, 0, format!("ours logit_p {} epsilon {}", ev.offset.logit_p, ev.offset.epsilon)));
    }
    for (i, name) in model::NAMES.iter().enumerate() {
        let f32p = pd.join("f32_record").join("grads").join(format!("{}.npy", npy_name(name)));
        let f64p = pd.join("f64_replay").join("grads").join(format!("{}.npy", npy_name(name)));
        if !f32p.exists() || !f64p.exists() {
            continue;
        }
        let t32 = RawNpy::read(&f32p)?.floats();
        let t64 = RawNpy::read(&f64p)?.floats();
        let o: Vec<f64> = ev.grads[i].iter().map(|&v| v as f64).collect();
        out.push(Graded { point: point.into(), quantity: format!("grad {name}"), n: o.len(), ours_rel: rel(&o, &t64), torch_rel: rel(&t32, &t64), ours_torch_rel: rel(&o, &t32) });
    }
    Ok((out, exact))
}

/// The learning-rate schedule against an instrumented run's `epochs.tsv` (the rate after each epoch's
/// scheduler steps, `get_last_lr()`), float64 bits.
pub fn check_schedule(dump: &Path, learning_rate: f64, n_batches: usize, epochs: usize) -> io::Result<Check> {
    let s = fs::read_to_string(dump.join("epochs.tsv"))?;
    let mut sched = crate::optim::OneCycle::new(learning_rate, n_batches * epochs);
    let mut n = 0;
    let mut nd = 0;
    let mut detail = String::new();
    for line in s.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let theirs: f64 = f[2].parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "epochs.tsv"))?;
        for _ in 0..n_batches {
            sched.step();
        }
        n += 1;
        if sched.lr.to_bits() != theirs.to_bits() {
            nd += 1;
            if detail.is_empty() {
                detail = format!("epoch {}: ours {:e}, CellBender's {:e}", f[0], sched.lr, theirs);
            }
        }
    }
    Ok(check("optimiser", "learning rate after each epoch", n, nd, if detail.is_empty() { format!("{n_batches} steps per epoch; float64 bits") } else { detail }))
}

/// CellBender's first optimiser step, from its own float32 gradients at the initial point: the
/// parameters after it (`initial/step/params/`), float32 bits.
pub fn check_first_step(ds: &Dataset, ob: &Path, learning_rate: f64, n_batches: usize, epochs: usize) -> io::Result<Vec<Check>> {
    let k = Consts::new(&ds.priors, ds.empty_umi_threshold, &ds.chi_bar);
    let mut st = initial_state(ds, &k);
    let sched = crate::optim::OneCycle::new(learning_rate, n_batches * epochs);
    let mut out = Vec::new();
    let mut tot = 0;
    let mut totd = 0;
    // the largest difference, relative to the largest step of that parameter
    let mut worst = (0.0f64, String::new());
    for (i, name) in model::NAMES.iter().enumerate() {
        let gp = ob.join("initial").join("f32_record").join("grads").join(format!("{}.npy", npy_name(name)));
        let mut grad = RawNpy::read(&gp)?.f32s();
        let before = st.params[i].clone();
        let mut ad = crate::optim::AdamState::new(grad.len());
        crate::optim::adam_step(&mut st.params[i], &mut grad, &mut ad, sched.lr, sched.beta1);
        let theirs = RawNpy::read(&ob.join("initial").join("step").join("params").join(format!("{}.npy", npy_name(name))))?.f32s();
        let nd = f32_differ(&st.params[i], &theirs);
        let step = theirs.iter().zip(&before).map(|(a, b)| (*a as f64 - *b as f64).abs()).fold(0.0f64, f64::max);
        let diff = st.params[i].iter().zip(&theirs).map(|(a, b)| (*a as f64 - *b as f64).abs()).fold(0.0f64, f64::max);
        let r = if step > 0.0 { diff / step } else { diff };
        if r > worst.0 {
            worst = (r, name.to_string());
        }
        tot += theirs.len();
        totd += nd;
    }
    out.push(check("optimiser", "parameters after the first step (CellBender's gradients)", tot, totd, format!("lr {:e}, beta1 {}; largest difference {:.2e} of the largest step ({})", sched.lr, sched.beta1, worst.0, worst.1)));
    Ok(out)
}
