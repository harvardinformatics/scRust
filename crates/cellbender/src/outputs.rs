//! CellBender's outputs given its posterior (docs/PLAN.md Part H, H1 step 8; M50): the two count
//! `.h5` files (`run.write_denoised_count_matrix`, `io.write_matrix_to_cellranger_h5`), the
//! posterior file (`io.write_posterior_coo_to_h5`), the metrics (`run.collect_output_metrics`),
//! the cell barcodes (`run.write_cell_barcodes_csv`), and the count data out (A3): `denoised/`,
//! the filtered file's counts, and `cells/`, the raw counts of the barcodes called cells, as the
//! workflow's `cellbendercells_matrix.R` builds them.
//!
//! The library computes [`Outputs`] in memory from typed inputs; the writers turn them into files.

use std::io;
use std::path::Path;

use hdf5io::{Container, Dtype};

use crate::dataset::Dataset;
use crate::estimate::{self, Csr, Estimate, Posterior, CELL_PROB_CUTOFF};
use crate::npnum;
use crate::pytables::{self, Flavor};

/// `1. - consts.TRAINING_FRACTION`.
pub const FRACTION_DATA_USED_FOR_TESTING: f64 = 1.0 - 0.9;

fn h5err(e: hdf5io::Error) -> io::Error {
    io::Error::from(e)
}

fn invalid(m: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, m)
}

/// The raw `.h5` as CellBender reads it: the counts (barcodes x features), and the string arrays
/// with the sizes of their `S<n>` types (CellBender writes them back with the same types).
#[derive(Clone, Debug)]
pub struct RawFile {
    pub counts: Csr,
    pub barcodes: Vec<String>,
    pub barcode_size: usize,
    pub names: Vec<String>,
    pub name_size: usize,
    pub ids: Vec<String>,
    pub id_size: usize,
    pub types: Vec<String>,
    pub type_size: usize,
    pub genomes: Vec<String>,
    pub genome_size: usize,
    /// The features' lines (`id\tname\ttype`) for the 10x directories.
    pub feature_lines: Vec<String>,
}

fn str_size(d: &hdf5io::Dataset) -> io::Result<usize> {
    match d.dtype().map_err(h5err)? {
        Dtype::Str { size: Some(n), .. } => Ok(n),
        t => Err(invalid(format!("a string array of type {t:?}, not fixed-length"))),
    }
}

impl RawFile {
    /// Reads a Cell Ranger v3 `raw_feature_bc_matrix.h5`.
    pub fn read(path: &Path) -> io::Result<RawFile> {
        let counts = hdf5io::tenx::read_counts(path).map_err(h5err)?;
        let f = hdf5io::File::open(path).map_err(h5err)?;
        let m = f.group("matrix").map_err(h5err)?;
        let ft = m.group("features").map_err(h5err)?;
        let strings = |g: &hdf5io::Group, name: &str| -> io::Result<(Vec<String>, usize)> {
            let d = g.dataset(name).map_err(h5err)?;
            Ok((d.read_strings().map_err(h5err)?, str_size(&d)?))
        };
        let (barcodes, barcode_size) = strings(&m, "barcodes")?;
        let (names, name_size) = strings(&ft, "name")?;
        let (ids, id_size) = strings(&ft, "id")?;
        let (types, type_size) = strings(&ft, "feature_type")?;
        let (genomes, genome_size) = strings(&ft, "genome")?;
        let data_t = m.dataset("data").and_then(|d| d.dtype()).map_err(h5err)?;
        if data_t != (Dtype::Int { size: 4, signed: true }) {
            return Err(invalid(format!("{}: /matrix/data is {data_t:?}; CellBender's outputs are written for int32 counts", path.display())));
        }
        Ok(RawFile { counts: Csr::from_csc(&counts.matrix), barcodes, barcode_size, names, name_size, ids, id_size, types, type_size, genomes, genome_size, feature_lines: counts.feature_lines })
    }
}

impl Csr {
    /// From scio's genes x barcodes CSC (the 10x layout): the same arrays read as barcodes x
    /// genes, each row's entries in increasing feature order.
    pub fn from_csc(m: &scio::CscMatrix) -> Csr {
        let mut indices = Vec::with_capacity(m.i.len());
        let mut data = Vec::with_capacity(m.x.len());
        for j in 0..m.ncol {
            let mut row: Vec<(u32, i64)> = (m.p[j]..m.p[j + 1]).map(|k| (m.i[k], m.x[k] as i64)).collect();
            row.sort_by_key(|e| e.0);
            for (g, v) in row {
                indices.push(g);
                data.push(v);
            }
        }
        Csr { nrow: m.ncol, ncol: m.nrow, indptr: m.p.clone(), indices, data }
    }
}

/// The droplets' latent variables at their MAP, per analysed barcode (`Posterior.latents_map`),
/// float64, in the order the posterior file holds them.
#[derive(Clone, Debug, PartialEq)]
pub struct Latents {
    /// (name, values, shape).
    pub items: Vec<(String, Vec<f64>, Vec<u64>)>,
}

impl Latents {
    pub fn get(&self, name: &str) -> io::Result<(&[f64], &[u64])> {
        self.items.iter().find(|e| e.0 == name).map(|e| (&e.1[..], &e.2[..])).ok_or_else(|| invalid(format!("no latent {name}")))
    }
}

/// The global parameters CellBender writes (`pyro.param`): `chi_ambient` over the analysed
/// features (float32), the empty droplets' size, the cells' size spread, the swapping fraction's
/// Beta parameters.
#[derive(Clone, Debug, PartialEq)]
pub struct Globals {
    pub chi_ambient: Vec<f32>,
    pub d_empty_loc: f64,
    pub d_empty_scale: f64,
    pub d_cell_scale: f64,
    pub rho: Option<[f64; 2]>,
}

/// The learning curve (`model.loss`).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct LearningCurve {
    pub train_epoch: Vec<i64>,
    pub train_elbo: Vec<f64>,
    pub test_epoch: Vec<i64>,
    pub test_elbo: Vec<f64>,
    pub lr_epoch: Vec<i64>,
    pub lr_value: Vec<f64>,
}

/// Reads the posterior file (`io.load_posterior_from_h5`).
pub fn read_posterior(path: &Path) -> io::Result<(Posterior, Latents)> {
    let f = hdf5io::File::open(path).map_err(h5err)?;
    let g = f.group("posterior_noise_log_prob").map_err(h5err)?;
    let m: Vec<i64> = g.dataset("m_index").and_then(|d| d.read()).map_err(h5err)?;
    let c: Vec<i64> = g.dataset("noise_count").and_then(|d| d.read()).map_err(h5err)?;
    let log_prob: Vec<f32> = g.dataset("log_prob").and_then(|d| d.read()).map_err(h5err)?;
    let shape: Vec<i64> = g.dataset("shape").and_then(|d| d.read()).map_err(h5err)?;
    let index_int64 = g.dataset("m_index").and_then(|d| d.dtype()).map_err(h5err)? == (Dtype::Int { size: 8, signed: true });
    let lp_t = g.dataset("log_prob").and_then(|d| d.dtype()).map_err(h5err)?;
    if lp_t != (Dtype::Float { size: 4 }) || shape.len() != 2 || m.len() != c.len() || m.len() != log_prob.len() {
        return Err(invalid(format!("{}: the posterior is not CellBender 0.3.2's (log_prob {lp_t:?}, shape {shape:?})", path.display())));
    }
    let md = f.group("metadata").map_err(h5err)?;
    let mut offsets = Vec::new();
    if md.exists("noise_count_offsets_keys").map_err(h5err)? {
        let k: Vec<i64> = md.dataset("noise_count_offsets_keys").and_then(|d| d.read()).map_err(h5err)?;
        let v: Vec<f64> = md.dataset("noise_count_offsets_values").and_then(|d| d.read()).map_err(h5err)?;
        offsets = k.into_iter().zip(v).collect();
    }
    if f.exists("regularized_posterior_noise_log_prob").map_err(h5err)? {
        return Err(invalid(format!("{}: a regularised posterior; the workflow runs without posterior regularisation", path.display())));
    }
    let lg = f.group("droplet_latents_map").map_err(h5err)?;
    let mut items = Vec::new();
    for name in lg.members().map_err(h5err)? {
        let d = lg.dataset(&name).map_err(h5err)?;
        if d.dtype().map_err(h5err)? != (Dtype::Float { size: 8 }) {
            return Err(invalid(format!("{}: latent {name} is not float64", path.display())));
        }
        items.push((name, d.read::<f64>().map_err(h5err)?, d.shape().map_err(h5err)?));
    }
    let p = Posterior { m, c, log_prob, shape: [shape[0], shape[1]], index_int64, offsets };
    if p.index_int64 != Posterior::index_int64_for(p.shape) {
        return Err(invalid(format!("{}: index dtype int64={} for shape {:?}", path.display(), p.index_int64, p.shape)));
    }
    Ok((p, Latents { items }))
}

/// Reads the global parameters and the learning curve from a CellBender output `.h5` (what
/// training produces; M51 computes them).
pub fn read_globals_and_curve(path: &Path, analyzed_gene_inds: &[usize]) -> io::Result<(Globals, LearningCurve)> {
    let f = hdf5io::File::open(path).map_err(h5err)?;
    let g = f.group("global_latents").map_err(h5err)?;
    let num = |name: &str| -> io::Result<f64> { Ok(g.dataset(name).and_then(|d| d.read::<f64>()).map_err(h5err)?[0]) };
    let ambient: Vec<f64> = g.dataset("ambient_expression").and_then(|d| d.read()).map_err(h5err)?;
    let chi_ambient = analyzed_gene_inds.iter().map(|&i| ambient[i] as f32).collect();
    let rho = if g.exists("swapping_fraction_dist_params").map_err(h5err)? {
        let r: Vec<f64> = g.dataset("swapping_fraction_dist_params").and_then(|d| d.read()).map_err(h5err)?;
        Some([r[0], r[1]])
    } else {
        None
    };
    let globals = Globals { chi_ambient, d_empty_loc: num("empty_droplet_size_lognormal_loc")?, d_empty_scale: num("empty_droplet_size_lognormal_scale")?, d_cell_scale: num("cell_size_lognormal_std")?, rho };
    let md = f.group("metadata").map_err(h5err)?;
    let i = |name: &str| -> io::Result<Vec<i64>> { md.dataset(name).and_then(|d| d.read()).map_err(h5err) };
    let x = |name: &str| -> io::Result<Vec<f64>> { md.dataset(name).and_then(|d| d.read()).map_err(h5err) };
    let curve = LearningCurve {
        train_epoch: i("learning_curve_train_epoch")?,
        train_elbo: x("learning_curve_train_elbo")?,
        test_epoch: i("learning_curve_test_epoch")?,
        test_elbo: x("learning_curve_test_elbo")?,
        lr_epoch: i("learning_curve_learning_rate_epoch")?,
        lr_value: x("learning_curve_learning_rate_value")?,
    };
    Ok((globals, curve))
}

/// One metric's value (`collect_output_metrics`).
#[derive(Clone, Debug, PartialEq)]
pub enum Metric {
    Int(i64),
    Float(f64),
    Text(String),
}

/// The 17 metrics, in the original's order.
#[derive(Clone, Debug, PartialEq)]
pub struct Metrics {
    pub items: Vec<(&'static str, Metric)>,
}

/// Python's `repr` of a float (and numpy's, 1.21): the shortest round-trip digits, in exponent
/// form when the exponent is below -4 or at least 16.
pub fn py_float_repr(x: f64) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf".into() } else { "inf".into() };
    }
    let e = format!("{x:e}"); // shortest digits: d[.ddd]e<exp>
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let neg = mant.starts_with('-');
    let digits: String = mant.chars().filter(|c| c.is_ascii_digit()).collect();
    let sign = if neg { "-" } else { "" };
    if !(-4..16).contains(&exp) {
        let m = if digits.len() > 1 { format!("{}.{}", &digits[..1], &digits[1..]) } else { digits.clone() };
        return format!("{sign}{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs());
    }
    let point = exp + 1; // digits before the decimal point
    let s = if point <= 0 {
        format!("0.{}{}", "0".repeat((-point) as usize), digits)
    } else if point as usize >= digits.len() {
        format!("{}{}.0", digits, "0".repeat(point as usize - digits.len()))
    } else {
        format!("{}.{}", &digits[..point as usize], &digits[point as usize..])
    };
    format!("{sign}{s}")
}

impl Metrics {
    /// `df.to_csv(index=True, header=False, float_format='%.3f')`: with every value a number the
    /// column is float64 and each is written `%.3f`; with the text (20 epochs or fewer) it is an
    /// object column, written as Python's `str`.
    pub fn csv(&self) -> String {
        let numeric = self.items.iter().all(|(_, v)| !matches!(v, Metric::Text(_)));
        let mut s = String::new();
        for (k, v) in &self.items {
            let val = match (v, numeric) {
                (Metric::Int(i), true) => rcompat::cxx::fixed(*i as f64, 3),
                (Metric::Float(x), true) => rcompat::cxx::fixed(*x, 3),
                (Metric::Int(i), false) => i.to_string(),
                (Metric::Float(x), false) => py_float_repr(*x),
                (Metric::Text(t), _) => if t.contains(',') { format!("\"{t}\"") } else { t.clone() },
            };
            s.push_str(&format!("{k},{val}\n"));
        }
        s
    }
}

/// `collect_output_metrics(dataset, denoised, fpr, cell_logic = p >= 0.5, loss)`.
pub fn metrics(ds: &Dataset, est: &Estimate, p_cell: &[f64], fpr: f64, curve: &LearningCurve) -> Metrics {
    let raw = &est.raw_cells; // the raw matrix as CellBender holds it by now: rows outside the cells zeroed
    let total_raw_counts = raw.sum();
    let total_output_counts = est.denoised.sum();
    let total_counts_removed = total_raw_counts - total_output_counts;
    let cell_logic: Vec<bool> = p_cell.iter().map(|&q| q >= CELL_PROB_CUTOFF).collect();
    let total_raw_in_cells: i64 = ds.analyzed_barcode_inds.iter().zip(&cell_logic).filter(|(_, &c)| c).map(|(&b, _)| raw.row_sum(b)).sum();
    let removed_from_cells = total_raw_in_cells - total_output_counts;
    let found_cells = cell_logic.iter().filter(|&&c| c).count() as i64;
    let expected_cells = ds.priors.expected_cells;
    let n_an = ds.analyzed_barcode_inds.len() as i64;
    let elbo = &curve.train_elbo;
    let convergence = if elbo.len() > 20 {
        let n = elbo.len();
        let steps = [(elbo[n - 3] - elbo[n - 4]).abs(), (elbo[n - 2] - elbo[n - 3]).abs()];
        Metric::Float(npnum::mean_f64(&steps) / npnum::std_f64(&elbo[n - 20..]))
    } else {
        Metric::Text("not enough training epochs to compute (requires more than 20)".into())
    };
    let change = if !elbo.is_empty() { Metric::Float(elbo[elbo.len() - 1] - elbo[0]) } else { Metric::Int(0) };
    let items = vec![
        ("total_raw_counts", Metric::Int(total_raw_counts)),
        ("total_output_counts", Metric::Int(total_output_counts)),
        ("total_counts_removed", Metric::Int(total_counts_removed)),
        ("fraction_counts_removed", Metric::Float(total_counts_removed as f64 / total_raw_counts as f64)),
        ("total_raw_counts_in_cells", Metric::Int(total_raw_in_cells)),
        ("total_counts_removed_from_cells", Metric::Int(removed_from_cells)),
        ("fraction_counts_removed_from_cells", Metric::Float(removed_from_cells as f64 / total_raw_in_cells as f64)),
        ("average_counts_removed_per_cell", Metric::Float(removed_from_cells as f64 / found_cells as f64)),
        ("target_fpr", Metric::Float(fpr)),
        ("expected_cells", Metric::Int(expected_cells)),
        ("found_cells", Metric::Int(found_cells)),
        ("output_average_counts_per_cell", Metric::Float(total_output_counts as f64 / found_cells as f64)),
        ("ratio_of_found_cells_to_expected_cells", Metric::Float(found_cells as f64 / expected_cells as f64)),
        ("found_empties", Metric::Int(n_an - found_cells)),
        ("fraction_of_analyzed_droplets_that_are_nonempty", Metric::Float(found_cells as f64 / n_an as f64)),
        ("convergence_indicator", convergence),
        ("overall_change_in_train_elbo", change),
    ];
    Metrics { items }
}

/// Everything CellBender writes from its posterior, in memory.
#[derive(Clone, Debug)]
pub struct Outputs {
    pub estimate: Estimate,
    /// Per analysed barcode: `(raw - denoised) / (raw + 0.001)`, the raw counts being the zeroed matrix's.
    pub background_fraction: Vec<f64>,
    /// The cells (`p > 0.5`), as indices of the raw matrix, in the analysed order.
    pub cell_inds: Vec<usize>,
    pub metrics: Metrics,
    pub fpr: f64,
}

/// What the outputs are computed from.
pub struct Inputs<'a> {
    pub raw: &'a RawFile,
    pub dataset: &'a Dataset,
    pub posterior: &'a Posterior,
    pub latents: &'a Latents,
    pub globals: &'a Globals,
    pub curve: &'a LearningCurve,
    pub fpr: f64,
    /// For validation only: noise targets to use instead of computing them.
    pub targets: Option<&'a [f64]>,
}

/// The estimator, the metrics and `background_fraction`.
pub fn compute(inp: &Inputs) -> io::Result<Outputs> {
    let (p_cell, _) = inp.latents.get("p")?;
    let ds = inp.dataset;
    let est = estimate::estimate(inp.posterior, &inp.raw.counts, &ds.analyzed_barcode_inds, &ds.analyzed_gene_inds, p_cell, inp.fpr, inp.targets);
    let background_fraction = ds
        .analyzed_barcode_inds
        .iter()
        .map(|&b| {
            let raw = est.raw_cells.row_sum(b);
            let out = est.denoised.row_sum(b);
            (raw - out) as f64 / (raw as f64 + 0.001)
        })
        .collect();
    let metrics = metrics(ds, &est, p_cell, inp.fpr, inp.curve);
    Ok(Outputs { cell_inds: est.cell_inds.clone(), estimate: est, background_fraction, metrics, fpr: inp.fpr })
}

/// `_cell_barcodes.csv`: one barcode per line (`np.savetxt(fmt='%s')`).
pub fn cell_barcodes_csv(raw: &RawFile, out: &Outputs) -> String {
    out.cell_inds.iter().map(|&b| format!("{}\n", raw.barcodes[b])).collect()
}

fn index_is_64(n: usize) -> bool {
    n > i32::MAX as usize
}

/// Writes `<out>.h5` (`filtered` false: every raw barcode) or `<out>_filtered.h5` (the cells), as
/// `write_denoised_count_matrix` writes them.
pub fn write_h5(path: &Path, inp: &Inputs, out: &Outputs, filtered: bool) -> io::Result<()> {
    let raw = inp.raw;
    let ds = inp.dataset;
    let (p_cell, _) = inp.latents.get("p")?;
    let (z, zshape) = inp.latents.get("z")?;
    let (d, _) = inp.latents.get("d")?;
    let (eps, _) = inp.latents.get("epsilon")?;
    let n_an = ds.analyzed_barcode_inds.len();
    let logic: Vec<bool> = if filtered { p_cell.iter().map(|&q| q > CELL_PROB_CUTOFF).collect() } else { vec![true; n_an] };
    let barcode_inds: Vec<usize> = if filtered { out.cell_inds.clone() } else { (0..raw.counts.nrow).collect() };
    let pick = |v: &[f64]| -> Vec<f64> { v.iter().zip(&logic).filter(|(_, &l)| l).map(|(&x, _)| x).collect() };
    let zdim = zshape.get(1).copied().unwrap_or(1) as usize;
    let zsel: Vec<f64> = (0..n_an).filter(|&i| logic[i]).flat_map(|i| z[i * zdim..(i + 1) * zdim].iter().copied()).collect();
    let n_sel = logic.iter().filter(|&&l| l).count();

    let f = hdf5io::File::create(path).map_err(h5err)?;
    let e = |r: hdf5io::Result<hdf5io::Dataset>| -> io::Result<()> { r.map(|_| ()).map_err(h5err) };
    pytables::root_attrs(&f, "CellBender remove-background output").map_err(h5err)?;
    let mg = pytables::group(&f, "matrix", "Counts after background correction").map_err(h5err)?;
    let fg = pytables::group(&mg, "features", "Genes and other features measured").map_err(h5err)?;
    e(pytables::carray_strings(&fg, "name", &raw.names, raw.name_size, true))?;
    e(pytables::carray_strings(&fg, "id", &raw.ids, raw.id_size, true))?;
    e(pytables::carray_strings(&fg, "feature_type", &raw.types, raw.type_size, true))?;
    e(pytables::carray_strings(&fg, "genome", &raw.genomes, raw.genome_size, true))?;
    let bcs: Vec<String> = barcode_inds.iter().map(|&b| raw.barcodes[b].clone()).collect();
    e(pytables::carray_strings(&mg, "barcodes", &bcs, raw.barcode_size, false))?;
    // the counts, genes x barcodes in CSC: each barcode's row of the denoised matrix
    let dn = &out.estimate.denoised;
    let mut data: Vec<i32> = Vec::new();
    let mut indices: Vec<i64> = Vec::new();
    let mut indptr: Vec<i64> = vec![0];
    for &b in &barcode_inds {
        for k in dn.indptr[b]..dn.indptr[b + 1] {
            data.push(dn.data[k] as i32);
            indices.push(dn.indices[k] as i64);
        }
        indptr.push(indices.len() as i64);
    }
    let n = [data.len() as u64];
    e(pytables::carray(&mg, "data", &data, &n, true))?;
    // scipy's index dtype: int32 unless the matrix needs int64
    if index_is_64(data.len().max(raw.counts.ncol).max(bcs.len())) {
        e(pytables::carray(&mg, "indices", &indices, &n, true))?;
        e(pytables::carray(&mg, "indptr", &indptr, &[indptr.len() as u64], true))?;
    } else {
        let i32s = |v: &[i64]| -> Vec<i32> { v.iter().map(|&x| x as i32).collect() };
        e(pytables::carray(&mg, "indices", &i32s(&indices), &n, true))?;
        e(pytables::carray(&mg, "indptr", &i32s(&indptr), &[indptr.len() as u64], true))?;
    }
    e(pytables::carray(&mg, "shape", &[raw.counts.ncol as i32, bcs.len() as i32], &[2], true))?;

    let lg = pytables::group(&f, "droplet_latents", "Latent variables per droplet").map_err(h5err)?;
    let an: Vec<i64> = ds.analyzed_barcode_inds.iter().map(|&b| b as i64).collect();
    e(pytables::carray(&lg, "barcode_indices_for_latents", &an, &[an.len() as u64], true))?;
    e(pytables::carray(&lg, "gene_expression_encoding", &zsel, &[n_sel as u64, zdim as u64], true))?;
    e(pytables::carray(&lg, "cell_size", &pick(d), &[n_sel as u64], true))?;
    e(pytables::carray(&lg, "cell_probability", &pick(p_cell), &[n_sel as u64], true))?;
    e(pytables::carray(&lg, "droplet_efficiency", &pick(eps), &[n_sel as u64], true))?;
    e(pytables::carray(&lg, "background_fraction", &pick(&out.background_fraction), &[n_sel as u64], true))?;

    let gg = pytables::group(&f, "global_latents", "Global latent variables").map_err(h5err)?;
    let gl = inp.globals;
    let mut ambient = vec![0f64; raw.counts.ncol];
    for (k, &g) in ds.analyzed_gene_inds.iter().enumerate() {
        ambient[g] = gl.chi_ambient[k] as f64;
    }
    e(pytables::array(&gg, "ambient_expression", &ambient, &[ambient.len() as u64], Flavor::Numpy))?;
    e(pytables::array(&gg, "empty_droplet_size_lognormal_loc", &[gl.d_empty_loc], &[], Flavor::Python))?;
    e(pytables::array(&gg, "empty_droplet_size_lognormal_scale", &[gl.d_empty_scale], &[], Flavor::Python))?;
    e(pytables::array(&gg, "cell_size_lognormal_std", &[gl.d_cell_scale], &[], Flavor::Python))?;
    if let Some(r) = gl.rho {
        e(pytables::array(&gg, "swapping_fraction_dist_params", &r, &[2], Flavor::Numpy))?;
    }

    let md = pytables::group(&f, "metadata", "Metadata").map_err(h5err)?;
    let c = inp.curve;
    let list_i = |name: &str, v: &[i64]| e(pytables::array(&md, name, v, &[v.len() as u64], Flavor::Python));
    let list_f = |name: &str, v: &[f64]| e(pytables::array(&md, name, v, &[v.len() as u64], Flavor::Python));
    list_i("learning_curve_train_epoch", &c.train_epoch)?;
    list_f("learning_curve_train_elbo", &c.train_elbo)?;
    list_i("learning_curve_test_epoch", &c.test_epoch)?;
    list_f("learning_curve_test_elbo", &c.test_elbo)?;
    list_i("learning_curve_learning_rate_epoch", &c.lr_epoch)?;
    list_f("learning_curve_learning_rate_value", &c.lr_value)?;
    let an_bcs: Vec<String> = ds.analyzed_barcode_inds.iter().map(|&b| raw.barcodes[b].clone()).collect();
    e(pytables::array_strings(&md, "barcodes_analyzed", &an_bcs, raw.barcode_size, Flavor::Numpy))?;
    e(pytables::array(&md, "barcodes_analyzed_inds", &an, &[an.len() as u64], Flavor::Numpy))?;
    let fi: Vec<i64> = ds.analyzed_gene_inds.iter().map(|&g| g as i64).collect();
    e(pytables::array(&md, "features_analyzed_inds", &fi, &[fi.len() as u64], Flavor::Numpy))?;
    list_f("fraction_data_used_for_testing", &[FRACTION_DATA_USED_FOR_TESTING])?;
    list_f("target_false_positive_rate", &[out.fpr])?;
    e(pytables::array_strings(&md, "estimator", &["mckp".to_string()], 4, Flavor::Python))?;
    f.close().map_err(h5err)
}

/// Writes `<out>_posterior.h5` (`write_posterior_coo_to_h5`, no regularised posterior, empty kwargs).
pub fn write_posterior(path: &Path, p: &Posterior, latents: &Latents, n_genes: usize) -> io::Result<()> {
    let f = hdf5io::File::create(path).map_err(h5err)?;
    let e = |r: hdf5io::Result<hdf5io::Dataset>| -> io::Result<()> { r.map(|_| ()).map_err(h5err) };
    pytables::root_attrs(&f, "CellBender remove-background posterior noise count probabilities").map_err(h5err)?;
    let md = pytables::group(&f, "metadata", "Posterior metadata").map_err(h5err)?;
    let n = [p.m.len() as u64];
    let g = n_genes as i64;
    let bi: Vec<i64> = p.m.iter().map(|&m| m / g).collect();
    let fi: Vec<i64> = p.m.iter().map(|&m| m % g).collect();
    let as32 = |v: &[i64]| -> Vec<i32> { v.iter().map(|&x| x as i32).collect() };
    if p.index_int64 {
        e(pytables::carray(&md, "barcode_inds", &bi, &n, true))?;
        e(pytables::carray(&md, "feature_inds", &fi, &n, true))?;
    } else {
        e(pytables::carray(&md, "barcode_inds", &as32(&bi), &n, true))?;
        e(pytables::carray(&md, "feature_inds", &as32(&fi), &n, true))?;
    }
    if !p.offsets.is_empty() {
        let k: Vec<i64> = p.offsets.iter().map(|e| e.0).collect();
        let v: Vec<f64> = p.offsets.iter().map(|e| e.1).collect();
        e(pytables::carray(&md, "noise_count_offsets_keys", &k, &[k.len() as u64], true))?;
        e(pytables::carray(&md, "noise_count_offsets_values", &v, &[v.len() as u64], true))?;
    }
    let pg = pytables::group(&f, "posterior_noise_log_prob", "Posterior noise count log probabilities").map_err(h5err)?;
    e(pytables::carray(&pg, "log_prob", &p.log_prob, &n, true))?;
    if p.index_int64 {
        e(pytables::carray(&pg, "m_index", &p.m, &n, true))?;
        e(pytables::carray(&pg, "noise_count", &p.c, &n, true))?;
    } else {
        e(pytables::carray(&pg, "m_index", &as32(&p.m), &n, true))?;
        e(pytables::carray(&pg, "noise_count", &as32(&p.c), &n, true))?;
    }
    e(pytables::carray(&pg, "shape", &p.shape, &[2], true))?;
    let lg = pytables::group(&f, "droplet_latents_map", "Latent variables per droplet").map_err(h5err)?;
    for (name, v, shape) in &latents.items {
        e(pytables::carray(&lg, name, v, shape, true))?;
    }
    pytables::group(&f, "kwargs", "Function arguments for posterior").map_err(h5err)?;
    pytables::group(&f, "kwargs_regularized", "Function arguments for regularized posterior").map_err(h5err)?;
    f.close().map_err(h5err)
}

/// Count data out (A3): `denoised/`, the filtered file's counts (the cells, in the analysed
/// order, background removed).
pub fn denoised_counts(raw: &RawFile, out: &Outputs) -> io::Result<scio::Counts> {
    let dn = &out.estimate.denoised;
    let mut p = vec![0usize];
    let mut i = Vec::new();
    let mut x = Vec::new();
    for &b in &out.cell_inds {
        for k in dn.indptr[b]..dn.indptr[b + 1] {
            i.push(dn.indices[k]);
            x.push(dn.data[k] as f64);
        }
        p.push(i.len());
    }
    let m = scio::CscMatrix { nrow: raw.counts.ncol, ncol: out.cell_inds.len(), p, i, x };
    scio::Counts::new(m, out.cell_inds.iter().map(|&b| raw.barcodes[b].clone()).collect(), raw.feature_lines.clone())
}

/// Count data out (A3): `cells/`, the raw counts of the barcodes CellBender calls cells, in the raw
/// matrix's barcode order, barcodes without counts dropped (the workflow's `cellbendercells_matrix.R`).
pub fn cells_counts(raw: &RawFile, out: &Outputs) -> io::Result<scio::Counts> {
    let mut is_cell = vec![false; raw.counts.nrow];
    for &b in &out.cell_inds {
        is_cell[b] = true;
    }
    let r = &raw.counts;
    let mut p = vec![0usize];
    let mut i = Vec::new();
    let mut x = Vec::new();
    let mut bcs = Vec::new();
    for b in 0..r.nrow {
        if !is_cell[b] || r.row_sum(b) == 0 {
            continue;
        }
        for k in r.indptr[b]..r.indptr[b + 1] {
            if r.data[k] != 0 {
                i.push(r.indices[k]);
                x.push(r.data[k] as f64);
            }
        }
        p.push(i.len());
        bcs.push(raw.barcodes[b].clone());
    }
    let m = scio::CscMatrix { nrow: r.ncol, ncol: bcs.len(), p, i, x };
    scio::Counts::new(m, bcs, raw.feature_lines.clone())
}
