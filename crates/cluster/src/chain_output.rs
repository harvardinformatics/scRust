//! `scrust cluster`'s outputs from the chain (docs/PLAN.md C3, "Outputs"), written by an
//! [`Observer`] as each stage finishes, so the stages need not be kept:
//!
//! - `pca/`: RunPCA's result in `scrust pca`'s layout (`pca::output`);
//! - `neighbors/`: FindNeighbors' result in `scrust neighbors`' layout (`neighbors::output`);
//! - the labels' files (`seurat_clusters.tsv`, `clusters.tsv`, the levels, `cluster_ids.txt`,
//!   `nclusters.txt`, `optimizer_ids.tsv`; [`crate::output`]);
//! - `metadata.tsv`: `barcode`, `nCount_RNA` and `nFeature_RNA` (when known), `percent.mt`
//!   (when asked for, M15b), each `res.` column, `seurat_clusters`, `silhouette_width` and
//!   `silhouette_other`, `neighborhood_purity` and `purity_maximum` (when computed), then the
//!   columns of `--metadata`;
//! - with `--keep-stages`: `sct/` in `scrust sctransform`'s layout (`sctransform::output`), and
//!   every random start's partition (`stages/<column>_partitions.npy`);
//! - with `--export` (M13): `sct/` with the SCT assay's corrected counts and their `log1p`
//!   (`sctransform::correct`), and `metadata.tsv`'s `nCount_SCT` and `nFeature_SCT`;
//! - with `--dump-stages <level>`: `stages/`, the stage dumps of M8's instrumented runs in their
//!   layout (context `chain`): S2a-S2d, S3, K3 (Annoy's items), K4 (`annoy.ann`), K5, K7, K8, K9
//!   (purity; its neighbour lists with `purity_lists`; the certificate's flagged pairs, which R
//!   has not), the `.Random.seed` checkpoints and the scalars, so `scrust validate cluster`
//!   compares them block by block.
//!
//! Each staged start writes what its stages make, and copies what it was given (`pca/` and
//! `neighbors/` from `scrust pca`'s and `scrust neighbors`' directories), so every route writes
//! the same files.
//!
//! **Two ways to write** (M15). On the staged starts the writer is the chain's [`Observer`] and
//! writes each stage as it is made (`write_stages`). From the counts, the chain is
//! [`crate::chain::cluster_counts`], whose result holds every stage the files need: the writer then
//! only observes (the stage dumps and the timings) and writes the files from the result afterwards
//! ([`Writer::write_clustered`]), through the same code, so both give the same bytes. That is how
//! `scrust cluster --counts` and `scrust doubletfinder --recluster` write theirs.

use crate::chain::{Clustered, Observer};
use crate::find_clusters::FindClusters;
use crate::metadata::RnaMetadata;
use crate::purity::Purity;
use crate::silhouette::Silhouette;
use neighbors::Neighbors;
use pca::Pca;
use scio::stages::{DumpLevel, StageRecorder};
use scio::{fmt17, Json};
use sctransform::Sct;
use std::io;
use std::path::{Path, PathBuf};

/// The context of the chain's stage dumps (M8's instrumented runs have one, `chain`).
pub const CTX: &str = "chain";

/// R's digest of a `.Random.seed` (`cl_rng_digest()` in `validation/R/lib/clustering.R`): the
/// SHA-256 of its integers joined by commas.
pub fn rng_digest(state: &[i32]) -> String {
    let text: Vec<String> = state.iter().map(|v| v.to_string()).collect();
    scio::sha256::hex(text.join(",").as_bytes())
}

/// Writes the chain's outputs into `out`.
/// metadata.tsv's manifest description: its columns in order. Without percent.mt and sizeFactor it is the text
/// every earlier binary wrote, so those outputs are unchanged.
fn metadata_description(percent_mt: bool, size_factor: bool) -> String {
    format!(
        "one row per cell, in the counts' column order: barcode, nCount_RNA, nFeature_RNA, {}nCount_SCT and nFeature_SCT (with --export), each res. column, seurat_clusters, silhouette_width, silhouette_other, neighborhood_purity, purity_maximum, {}then --metadata's columns; Seurat's meta.data",
        if percent_mt {
            "percent.mt (PercentageFeatureSet of the mitochondrial features; summary.json's result.sctransform.percent_mt says which), "
        } else {
            ""
        },
        if size_factor { "sizeFactor (scuttle's librarySizeFactors(), centred to mean 1; --log-norm-counts), " } else { "" },
    )
}

pub struct Writer {
    pub out: PathBuf,
    pub barcodes: Vec<String>,
    /// The counts' features (id, name), when known: `sct/`'s genes and the loadings' rows.
    pub features: Option<Vec<(String, String)>>,
    pub rna: Option<RnaMetadata>,
    /// `--metadata`'s columns: names and, per column, the cells' values.
    pub extra: Option<(Vec<String>, Vec<Vec<String>>)>,
    pub keep_stages: bool,
    /// `--export` (M13): `sct/` with the corrected counts, `nCount_SCT` and `nFeature_SCT`; the
    /// command and the input's checksums the normalised matrices' comment lines give.
    pub export: bool,
    pub command: String,
    pub input_checksums: Vec<(String, String)>,
    /// `nCount_SCT` and `nFeature_SCT`, from the corrected counts, once made.
    pub sct_columns: Option<(Vec<f64>, Vec<u32>)>,
    /// `sct/`'s entries in the manifest, once written.
    pub sct_entries: Vec<scio::manifest::Entry>,
    /// The graphs' stored entries (`neighbors/`), once made.
    pub graph_nnz: Option<(usize, usize)>,
    /// SCTransform's bin size (`vst`'s `bin_size`, which `correct()` reuses), for the K10 dumps.
    pub sct_bin_size: usize,
    pub annoy: bool,
    /// Purity's neighbour lists in the stage dumps (R's `--purity-lists`).
    pub purity_lists: bool,
    pub threads: usize,
    /// FindNeighbors' parameters, for the stage dumps' scalars.
    pub neighbor_params: Option<neighbors::NeighborParams>,
    /// `seurat_clusters`' levels, once clustered.
    levels: Vec<String>,
    dumps: Option<StageRecorder>,
    /// What each stage contributes to `summary.json`'s `result` section.
    pub sct_result: Option<Json>,
    pub pca_result: Option<Json>,
    pub neighbors_result: Option<Json>,
    pub silhouette_result: Option<Json>,
    pub purity_result: Option<Json>,
    /// R's digests of `.Random.seed` after SCTransform and after RunPCA, and of `scale.data`.
    pub rng_after_sct: Option<String>,
    pub rng_after_pca: Option<String>,
    pub scale_data_sha256: Option<String>,
    /// The files written, relative to `out`.
    pub files: Vec<String>,
    /// Elapsed time (since the writer was made, [`Writer::started`]) and peak memory after each
    /// stage, for the run record.
    pub phases: Vec<(String, f64, Option<u64>)>,
    /// As the chain's observer, write each stage's files as it is made (the staged starts; the
    /// default). Off when the files come from a [`Clustered`] result ([`Writer::write_clustered`]):
    /// the observer then records only the stage dumps and the timings.
    pub write_stages: bool,
    start: std::time::Instant,
}

/// Peak resident set size of this process so far (`VmHWM`), in KiB.
pub fn peak_rss_kib() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    s.lines().find_map(|l| l.strip_prefix("VmHWM:")).and_then(|v| v.trim().trim_end_matches("kB").trim().parse().ok())
}

fn mkdir(d: &Path) -> io::Result<()> {
    std::fs::create_dir_all(d).map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", d.display())))
}

impl Writer {
    pub fn new(out: &Path, barcodes: Vec<String>, threads: usize) -> Writer {
        Writer {
            out: out.to_path_buf(),
            barcodes,
            features: None,
            rna: None,
            extra: None,
            keep_stages: false,
            export: false,
            command: String::new(),
            input_checksums: Vec::new(),
            sct_columns: None,
            sct_entries: Vec::new(),
            graph_nnz: None,
            sct_bin_size: 500,
            annoy: false,
            purity_lists: false,
            threads,
            neighbor_params: None,
            levels: Vec::new(),
            dumps: None,
            sct_result: None,
            pca_result: None,
            neighbors_result: None,
            silhouette_result: None,
            purity_result: None,
            rng_after_sct: None,
            rng_after_pca: None,
            scale_data_sha256: None,
            files: Vec::new(),
            phases: Vec::new(),
            write_stages: true,
            start: std::time::Instant::now(),
        }
    }

    /// When the writer was made: `phases` are timed from it.
    pub fn started(&self) -> std::time::Instant {
        self.start
    }

    /// Records stage dumps at `level` into `<out>/stages`.
    pub fn with_dumps(mut self, level: DumpLevel) -> Writer {
        let mut r = StageRecorder::new(&self.out.join("stages"), level);
        r.context(CTX);
        self.dumps = Some(r);
        self
    }

    pub fn dump_level(&self) -> Option<DumpLevel> {
        self.dumps.as_ref().map(|d| d.level)
    }

    /// Copies a stage directory's files into `<out>/<sub>` byte for byte (a staged start's
    /// `pca/` or `neighbors/`), with their `summary.json`'s `result` section for this run's.
    pub fn copy_stage(&mut self, from: &Path, sub: &str, files: &[&str]) -> io::Result<Option<Json>> {
        let d = self.out.join(sub);
        mkdir(&d)?;
        for f in files {
            let src = from.join(f);
            if src.is_file() {
                std::fs::copy(&src, d.join(f)).map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", src.display())))?;
                self.files.push(format!("{sub}/{f}"));
            }
        }
        let summary = from.join("summary.json");
        Ok(std::fs::read_to_string(&summary).ok().and_then(|t| Json::parse(&t).ok()).and_then(|j| j.get("result").cloned()))
    }

    /// The labels' files and `metadata.tsv`, once the clustering (and the scores) are done.
    pub fn finish_labels(&mut self, r: &FindClusters, s: Option<&Silhouette>, p: Option<&Purity>) -> io::Result<()> {
        mkdir(&self.out)?;
        let written = crate::output::write_labels(&self.out, &self.barcodes, r)?;
        self.files.extend(written.into_iter().filter(|f| f != "metadata.tsv"));
        self.write_metadata(r, s, p)?;
        if self.keep_stages {
            let st = self.out.join("stages");
            mkdir(&st)?;
            self.files.extend(crate::output::write_partitions(&st, r)?.into_iter().map(|f| format!("stages/{f}")));
        }
        Ok(())
    }

    fn write_metadata(&mut self, r: &FindClusters, s: Option<&Silhouette>, p: Option<&Purity>) -> io::Result<()> {
        let n = self.barcodes.len();
        let mut names: Vec<String> = Vec::new();
        let mut cols: Vec<Vec<String>> = Vec::new();
        if let Some(rna) = &self.rna {
            let (a, b) = rna.texts();
            names.push("nCount_RNA".into());
            cols.push(a);
            names.push("nFeature_RNA".into());
            cols.push(b);
            // percent.mt (M15b), when asked for: before SCTransform's columns, as the workflow's
            // objects hold it
            if let Some(pm) = rna.percent_mt_texts() {
                names.push(crate::covariates::PERCENT_MT.into());
                cols.push(pm);
            }
        }
        // with --export (M13): the SCT assay's columns, after the counts', as Seurat orders them
        if let Some((nc, nf)) = &self.sct_columns {
            names.push("nCount_SCT".into());
            cols.push(nc.iter().map(|&v| fmt17(v)).collect());
            names.push("nFeature_SCT".into());
            cols.push(nf.iter().map(|v| v.to_string()).collect());
        }
        for x in &r.resolutions {
            names.push(x.column.name.clone());
            cols.push(x.column.labels().into_iter().map(String::from).collect());
        }
        names.push("seurat_clusters".into());
        cols.push(r.seurat_clusters.labels().into_iter().map(String::from).collect());
        if let Some(s) = s {
            names.push("silhouette_width".into());
            cols.push(s.width.iter().map(|&w| if w.is_nan() && !s.computed { "NA".to_string() } else { fmt17(w) }).collect());
            names.push("silhouette_other".into());
            cols.push(s.other_labels(&r.seurat_clusters));
        }
        if let Some(p) = p {
            names.push("neighborhood_purity".into());
            cols.push(p.purity.iter().map(|&v| if v.is_nan() && !p.computed { "NA".to_string() } else { fmt17(v) }).collect());
            names.push("purity_maximum".into());
            cols.push(p.maximum_labels(&r.seurat_clusters));
        }
        if let Some((en, ec)) = &self.extra {
            names.extend(en.iter().cloned());
            cols.extend(ec.iter().cloned());
        }
        let mut t = String::from("barcode");
        for h in &names {
            t.push('\t');
            t.push_str(h);
        }
        t.push('\n');
        for i in 0..n {
            t.push_str(&self.barcodes[i]);
            for c in &cols {
                t.push('\t');
                t.push_str(&c[i]);
            }
            t.push('\n');
        }
        let p = self.out.join("metadata.tsv");
        std::fs::write(&p, t).map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", p.display())))?;
        self.files.push("metadata.tsv".into());
        Ok(())
    }

    /// Writes the stage dumps (`stages/index.tsv`, the arrays, `rng.npy`, `rng.tsv`,
    /// `stages.json`).
    pub fn finish_dumps(&mut self) -> io::Result<()> {
        if let Some(d) = self.dumps.take() {
            let names = d.writer.names();
            d.finish(&format!("scrust cluster {}", env!("CARGO_PKG_VERSION")))?;
            self.files.extend(names.into_iter().map(|f| format!("stages/{f}")));
            for f in ["index.tsv", "rng.npy", "rng.tsv", "stages.json"] {
                self.files.push(format!("stages/{f}"));
            }
        }
        Ok(())
    }

    /// `summary.json`'s `result` section: FindClusters' result (as `scrust cluster --snn` writes
    /// it), then each stage this run made or was given, R's digests and the scores.
    pub fn result_json(&self, r: &FindClusters) -> Json {
        result_sections(
            r,
            &ResultParts {
                sctransform: self.sct_result.clone(),
                scale_data_sha256: self.scale_data_sha256.clone(),
                pca: self.pca_result.clone(),
                rng_after_sct: self.rng_after_sct.clone(),
                rng_after_pca: self.rng_after_pca.clone(),
                neighbors: self.neighbors_result.clone(),
                silhouette: self.silhouette_result.clone(),
                purity: self.purity_result.clone(),
            },
        )
    }

    /// Takes the stages from the entry point's result ([`crate::chain::cluster_counts`]) and
    /// writes the files the observer writes on the staged starts, through the same code: `sct/`
    /// (with `--keep-stages` or `--export`, from the kept model), `pca/` and `neighbors/` (when the
    /// result kept them), and fills `summary.json`'s stage sections. The labels' files and
    /// `metadata.tsv` follow with [`Writer::finish_labels`], as on every route.
    pub fn write_clustered(&mut self, c: &Clustered) -> io::Result<()> {
        if c.cells != self.barcodes {
            return Err(io::Error::other("the result's cells are not the writer's"));
        }
        self.features = Some(c.features.clone());
        self.rna = Some(c.rna.clone());
        let s = &c.sct;
        self.sct_result = Some(s.summary.clone());
        self.scale_data_sha256 = Some(s.scale_data_sha256.clone());
        self.rng_after_sct = Some(rng_digest(&s.rng_exit));
        self.sct_columns = s.sct_columns.clone();
        if let Some(sct) = &s.kept {
            self.write_sct(sct)?;
        } else if self.keep_stages || self.export {
            return Err(io::Error::other("sct/ is asked for (--keep-stages, --export), but the result did not keep SCTransform's model"));
        }
        let p = &c.pca;
        self.pca_result = Some(p.summary.clone());
        self.rng_after_pca = Some(rng_digest(&p.rng_exit));
        if let Some((rows, pca)) = &p.kept {
            self.write_pca(rows, pca, &p.rng_exit)?;
        }
        let nb = &c.neighbors;
        self.neighbors_result = Some(nb.summary.clone());
        self.graph_nnz = Some(nb.nnz);
        if let Some(r) = &nb.kept {
            self.write_neighbors(r)?;
        }
        self.levels = c.chain.clusters.seurat_clusters.levels.clone();
        self.silhouette_result = c.chain.silhouette.as_ref().map(silhouette_json);
        self.purity_result = c.chain.purity.as_ref().map(|p| purity_json(p, &self.levels, &self.barcodes));
        Ok(())
    }

    /// `sct/` in `scrust sctransform`'s layout, with the corrected counts under `--export`, and
    /// its manifest entries (`--keep-stages` or `--export`; nothing otherwise).
    fn write_sct(&mut self, sct: &Sct) -> io::Result<()> {
        if !(self.keep_stages || self.export) {
            return Ok(());
        }
        let s = &sct.setup;
        let d = self.out.join("sct");
        mkdir(&d)?;
        let genes: Vec<sctransform::output::Gene> = self
            .features
            .as_ref()
            .expect("the counts' features")
            .iter()
            .map(|(id, name)| sctransform::output::Gene { id: id.clone(), name: name.clone() })
            .collect();
        let files = sctransform::output::write_outputs(&d, &self.barcodes, &genes, sct)?;
        self.files.extend(files.into_iter().map(|f| format!("sct/{f}")));
        let written = if self.export { sct.corrected.as_ref() } else { None };
        if let Some(c) = written {
            let names: Vec<String> = s.genes.iter().map(|&g| genes[g].name.clone()).collect();
            let (cc, dc) = sctransform::output::corrected_comments(&self.command, &self.input_checksums, c);
            let files = c.write(&d, &names, &self.barcodes, &cc, &dc, self.threads)?;
            self.files.extend(files.into_iter().map(|f| format!("sct/{f}")));
        }
        self.sct_entries = sctransform::output::manifest_entries("sct", s.n_cells, s.genes.len(), s.genes_step1.len(), sct.residuals.top_features.len(), written);
        Ok(())
    }

    /// `pca/` in `scrust pca`'s layout: `input_rows` are the PCA's input rows (rows of the
    /// counts), `exit` R's state after RunPCA.
    fn write_pca(&mut self, input_rows: &[usize], p: &Pca, exit: &[i32]) -> io::Result<()> {
        let d = self.out.join("pca");
        mkdir(&d)?;
        let feats: Vec<(String, String)> = match &self.features {
            Some(f) => input_rows.iter().map(|&r| f[r].clone()).collect(),
            None => return Err(io::Error::other("the PCA's features are not known")),
        };
        pca::output::write_outputs(&d, &self.barcodes, &feats, p, exit)?;
        self.files.extend(pca::output::FILES.iter().map(|f| format!("pca/{f}")));
        Ok(())
    }

    /// `neighbors/` in `scrust neighbors`' layout.
    fn write_neighbors(&mut self, r: &Neighbors) -> io::Result<()> {
        let d = self.out.join("neighbors");
        mkdir(&d)?;
        self.graph_nnz = Some((r.nn.nnz(), r.snn.nnz()));
        let files = neighbors::output::write_outputs(&d, &self.barcodes, r, self.annoy, self.threads)?;
        self.files.extend(files.into_iter().map(|f| format!("neighbors/{f}")));
        Ok(())
    }

    fn rec(&mut self) -> Option<&mut StageRecorder> {
        self.dumps.as_mut()
    }

    /// The manifest's entries (docs/PLAN.md C3f, M13) of every file this writer wrote or copied
    /// (`files`), each with its role, scale and identifiers; the tables' and arrays' shapes are
    /// read from the files ([`scio::manifest::Manifest::fill_shapes`]). Fails on a file it does
    /// not know, so that nothing goes undescribed.
    pub fn manifest_entries(&self) -> io::Result<Vec<scio::manifest::Entry>> {
        use scio::manifest::{Entry, Ids};
        let n = self.barcodes.len();
        let cells = |f: &str| Ids::named("cells", f, "barcode");
        let pca = pca::output::manifest_entries("pca");
        // the graphs' cells: metadata.tsv's, which every route writes (a staged start's
        // neighbors/ may hold R's graphs without knn_index.tsv)
        let nb = neighbors::output::manifest_entries("neighbors", n, self.graph_nnz, true, Some(Ids::named("cells", "metadata.tsv", "barcode")));
        // sct/ copied by a staged start (--sct with --keep-stages): its entries, shapes from the files
        let sct_copied: Vec<Entry> = sctransform::output::manifest_entries("sct", 0, 0, 0, 0, None)
            .into_iter()
            .map(|mut e| {
                e.shape = None;
                e
            })
            .collect();
        let stages = scio::manifest::stage_entries(&self.out, "stages")?;
        let mut out = Vec::new();
        let mut seen = std::collections::BTreeSet::new();
        for f in &self.files {
            if !seen.insert(f.clone()) {
                continue;
            }
            let found = |v: &[Entry]| v.iter().find(|e| &e.path == f).cloned();
            let e = match f.as_str() {
                "metadata.tsv" => Entry::new(f, "cell_metadata", "none", "tsv", &metadata_description(
                    self.rna.as_ref().is_some_and(|r| r.percent_mt.is_some()),
                    // scrust cluster --log-norm-counts (M31) puts sizeFactor first among the extra columns
                    self.extra.as_ref().is_some_and(|(names, _)| names.first().is_some_and(|n| n == "sizeFactor")),
                ))
                .header(true)
                .rows(cells(f)),
                "seurat_clusters.tsv" => Entry::new(f, "cluster_labels", "none", "tsv", "the cluster labels (seurat_clusters), as scrust doubletfinder --clusters reads them: barcode, seurat_clusters").header(true).rows(cells(f)),
                "seurat_clusters_levels.txt" => Entry::new(f, "cluster_levels", "none", "tsv", "seurat_clusters' levels, in the factor's order, one per line").header(false),
                "clusters.tsv" => Entry::new(f, "cluster_columns", "none", "tsv", "one column per resolution, named as Seurat names it (SCT_snn_res.0.8): barcode, then the columns").header(true).rows(cells(f)),
                "cluster_ids.txt" => Entry::new(f, "workflow_cluster_ids", "none", "tsv", "the identities' levels, as the workflow's write_cluster_metadata writes them, one per line").header(false),
                "nclusters.txt" => Entry::new(f, "workflow_nclusters", "none", "text", "their number, as the workflow's write_cluster_metadata writes it"),
                "optimizer_ids.tsv" => Entry::new(f, "optimizer_ids", "none", "tsv", "each resolution's modularity-optimizer result before GroupSingletons, numbered by size: barcode, then one column per resolution").header(true).rows(cells(f)),
                _ if f.ends_with("_levels.txt") && !f.contains('/') => Entry::new(f, "cluster_levels", "none", "tsv", "this resolution's column's levels, in the factor's order, one per line").header(false),
                _ if f.starts_with("pca/") => found(&pca).ok_or_else(|| io::Error::other(format!("{f}: a file of pca/ the manifest does not know")))?,
                _ if f.starts_with("neighbors/") => found(&nb).ok_or_else(|| io::Error::other(format!("{f}: a file of neighbors/ the manifest does not know")))?,
                _ if f.starts_with("sct/") => found(&self.sct_entries).or_else(|| found(&sct_copied)).ok_or_else(|| io::Error::other(format!("{f}: a file of sct/ the manifest does not know")))?,
                _ if f.starts_with("stages/") => found(&stages).ok_or_else(|| io::Error::other(format!("{f}: not among the stage dumps")))?,
                _ => return Err(io::Error::other(format!("{f}: a file the manifest does not know"))),
            };
            out.push(e);
        }
        // the stage files nobody listed by name (each one written is in stages/)
        for e in stages {
            if seen.insert(e.path.clone()) {
                out.push(e);
            }
        }
        Ok(out)
    }
}

impl Observer for Writer {
    fn sct(&mut self, sct: &Sct) -> io::Result<()> {
        if self.write_stages {
            let nf = self.features.as_ref().map_or(0, |f| f.len());
            self.sct_result = Some(sctransform::output::result_json(sct, nf));
            self.scale_data_sha256 = Some(sctransform::output::scale_data_sha256_r_order(&sct.residuals));
            self.rng_after_sct = Some(rng_digest(&sct.rng_exit));
            self.write_sct(sct)?;
            if let Some(c) = &sct.corrected {
                self.sct_columns = Some((c.n_count(), c.n_feature()));
            }
        }
        let bin_size = self.sct_bin_size;
        if let Some(r) = self.rec() {
            sctransform::record::record(r, CTX, &sct.setup, &sct.fits, sct.mean_cell_sum, &sct.reg, &sct.residuals, &sct.rng_entry, &sct.rng_exit)?;
            if let Some(c) = &sct.corrected {
                record_correct(r, &sct.setup.genes, c, &sct.rng_exit, sct.residuals.res_clip, bin_size);
            }
        }
        Ok(())
    }

    fn pca(&mut self, input_rows: &[usize], input: &[f64], p: &Pca, entry: Option<&[i32]>, exit: &[i32]) -> io::Result<()> {
        if self.write_stages {
            self.write_pca(input_rows, p, exit)?;
            self.pca_result = Some(pca::output::result_json(p, input_rows.len()));
            self.rng_after_pca = Some(rng_digest(exit));
        }
        if let Some(r) = self.rec() {
            pca::record::record(r, CTX, input_rows, input, p, entry, exit)?;
        }
        Ok(())
    }

    fn neighbors(&mut self, r: &Neighbors, ncol: usize) -> io::Result<()> {
        if self.write_stages {
            self.write_neighbors(r)?;
            self.neighbors_result = Some(neighbors::output::result_json(r, ncol));
        }
        let stages = self.out.join("stages");
        let np = self.neighbor_params.clone();
        if let Some(rec) = self.rec() {
            let (n, k, f) = (r.n, r.k, r.index.f());
            // K3: the items Annoy holds (getItemsVector), floats as doubles, cells x dims
            let mut items = vec![0.0f64; n * f];
            for i in 0..n {
                let it = r.index.get_item(i);
                for z in 0..f {
                    items[i + z * n] = it[z] as f64;
                }
            }
            rec.writer.add_f64("K3_items", CTX, items, n, f, "K3");
            // K5: every cell's neighbours (1-based, as R holds them) and float distances
            let mut idx = vec![0i32; n * k];
            let mut dist = vec![0.0f64; n * k];
            for i in 0..n {
                for j in 0..k {
                    idx[i + j * n] = r.nn_idx[i * k + j] + 1;
                    dist[i + j * n] = r.nn_dist[i * k + j] as f64;
                }
            }
            rec.writer.add_i32("K5_nn_index", CTX, idx, n, k, "K5");
            rec.writer.add_f64("K5_nn_dist", CTX, dist, n, k, "K5");
            mkdir(&stages)?;
            r.index.save(&stages.join("annoy.ann"))?;
            let self_first = (0..n).filter(|&i| r.nn_idx[i * k] == i as i32).count();
            let self_missing = (0..n).filter(|&i| !r.nn_idx[i * k..(i + 1) * k].contains(&(i as i32))).count();
            let int = |v: usize| Json::Int(v as i64);
            if let Some(p) = &np {
                rec.scalar(CTX, "annoy_metric", Json::Str(p.metric.seurat_name().into()));
                rec.scalar(CTX, "annoy_n_trees_arg", Json::Int(p.n_trees as i64));
                rec.scalar(CTX, "knn_search_k", Json::Int(p.search_k as i64));
            }
            for (key, v) in [
                ("annoy_f", int(f)),
                ("annoy_n_items", int(n)),
                ("annoy_n_trees", int(r.index.n_trees())),
                ("annoy_file_bytes", int(r.index.n_nodes() * r.index.node_bytes())),
                ("annoy_node_bytes", int(r.index.node_bytes())),
                ("annoy_n_nodes", int(r.index.n_nodes())),
                ("knn_k", int(k)),
                ("knn_self_first", int(self_first)),
                ("knn_self_missing", int(self_missing)),
            ] {
                rec.scalar(CTX, key, v);
            }
        }
        if self.dumps.is_some() {
            self.files.push("stages/annoy.ann".into());
        }
        Ok(())
    }

    fn clusters(&mut self, fc: &FindClusters) -> io::Result<()> {
        self.levels = fc.seurat_clusters.levels.clone();
        if let Some(rec) = self.rec() {
            let n = fc.n_cells;
            let nres = fc.resolutions.len();
            let mut opt = Vec::with_capacity(n * nres);
            let mut fin = Vec::with_capacity(n * nres);
            for x in &fc.resolutions {
                opt.extend(x.optimizer.ids.iter().map(|&v| v as i32));
                fin.extend(x.grouped.labels.iter().map(|l| l.map_or(-1, |v| v as i32)));
            }
            rec.writer.add_i32("K7_optimizer_ids", CTX, opt, n, nres, "K7");
            rec.writer.add_i32("K7_final_ids", CTX, fin, n, nres, "K7");
            if let Some(s) = fc.rng_after() {
                rec.rng(CTX, "K7", "groupsingletons_exit", s.clone());
            }
            let p = &fc.params;
            for (key, v) in [
                ("optimizer_modularity_function", Json::Int(p.modularity_fxn as i64)),
                ("optimizer_resolution", Json::nums(&p.resolutions)),
                ("optimizer_algorithm", Json::Int(p.algorithm as i64)),
                ("optimizer_n_start", Json::Int(p.n_start as i64)),
                ("optimizer_n_iter", Json::Int(p.n_iter as i64)),
                ("optimizer_random_seed", Json::Int(p.random_seed as i64)),
            ] {
                rec.scalar(CTX, key, v);
            }
            let last = fc.resolutions.last().expect("a resolution");
            let o = &last.optimizer;
            let sing: Vec<String> = last.grouped.singletons.iter().map(|v| v.to_string()).collect();
            for (key, v) in [
                ("optimizer_communities", Json::Int(o.n_communities as i64)),
                ("singletons", Json::strs(&sing)),
                ("n_singletons", Json::Int(sing.len() as i64)),
            ] {
                rec.scalar(CTX, key, v);
            }
        }
        Ok(())
    }

    fn silhouette(&mut self, s: &Silhouette) -> io::Result<()> {
        let n = s.width.len();
        let self_levels = self.levels.clone();
        let computed = s.computed;
        self.silhouette_result = Some(silhouette_json(s));
        if let Some(rec) = self.rec() {
            if computed {
                let nk = s.uclust.len();
                let nd = s.dims.len();
                rec.writer.add_f64("K8_silhouette_width", CTX, s.width.clone(), n, 1, "K8");
                rec.writer.add_i32("K8_silhouette_other", CTX, s.other.iter().map(|o| o.map_or(-1, |v| v as i32)).collect(), n, 1, "K8");
                // centroids: clusters x dims, column-major
                let mut c = vec![0.0; nk * nd];
                for k in 0..nk {
                    for d in 0..nd {
                        c[k + d * nk] = s.centroids[k * nd + d];
                    }
                }
                rec.writer.add_f64("K8_centroids", CTX, c, nk, nd, "K8");
                rec.writer.add_f64("K8_cluster_var", CTX, s.cluster_var.clone(), nk, 1, "K8");
            }
            rec.scalar(CTX, "silhouette_dims", Json::Int(s.dims.len() as i64));
            let lv: Vec<String> = s.uclust.iter().map(|&c| self_levels.get(c as usize).cloned().unwrap_or_default()).collect();
            rec.scalar(CTX, "silhouette_levels", Json::strs(&lv));
        }
        Ok(())
    }

    fn purity(&mut self, p: &Purity) -> io::Result<()> {
        let levels = self.levels.clone();
        self.purity_result = Some(purity_json(p, &levels, &self.barcodes));
        let lists = self.purity_lists;
        if let Some(rec) = self.rec() {
            if p.computed {
                let n = p.purity.len();
                let nk = p.uclust.len();
                rec.writer.add_f64("K9_dist50", CTX, p.dist_k.clone(), n, 1, "K9");
                rec.writer.add_i32("K9_neighbor_count", CTX, p.neighbor_count.iter().map(|&c| c as i32).collect(), n, 1, "K9");
                if lists {
                    if let Some((ptr, idx)) = &p.neighbor_lists {
                        rec.writer.add_i32("K9_neighbors_ptr", CTX, ptr.iter().map(|&v| v as i32).collect(), ptr.len(), 1, "K9");
                        rec.writer.add_i32("K9_neighbors_idx", CTX, idx.iter().map(|&v| v as i32 + 1).collect(), idx.len(), 1, "K9");
                    }
                }
                rec.writer.add_f64("K9_weights", CTX, p.weights.clone(), n, 1, "K9");
                // targets: cells x clusters, column-major
                let mut sums = vec![0.0; n * nk];
                for i in 0..n {
                    for c in 0..nk {
                        sums[i + c * n] = p.sums[i * nk + c];
                    }
                }
                rec.writer.add_f64("K9_sums", CTX, sums, n, nk, "K9");
                rec.writer.add_f64("K9_totals", CTX, p.totals.clone(), n, 1, "K9");
                rec.writer.add_f64("K9_purity", CTX, p.purity.clone(), n, 1, "K9");
                rec.writer.add_i32("K9_maximum", CTX, p.maximum.iter().map(|o| o.map_or(-1, |v| v as i32)).collect(), n, 1, "K9");
                // the certificate's flagged pairs (R has none): 1-based cells, the step (1:
                // findDistance, 3: findNeighbors), the kind (1: the median pair, on the radius by
                // construction; 2: other), the raw distance and the threshold
                let fl = &p.certificate.flags;
                if !fl.is_empty() {
                    let m = fl.len();
                    let mut pairs = vec![0i32; m * 2];
                    for (r, f) in fl.iter().enumerate() {
                        pairs[r] = f.i as i32 + 1;
                        pairs[r + m] = f.j as i32 + 1;
                    }
                    rec.writer.add_i32("K9_certificate_pairs", CTX, pairs, m, 2, "K9");
                    rec.writer.add_i32("K9_certificate_step", CTX, fl.iter().map(|f| if f.step == knn::purity::Step::KthDistance { 1 } else { 3 }).collect(), m, 1, "K9");
                    rec.writer.add_i32("K9_certificate_kind", CTX, fl.iter().map(|f| if f.kind == knn::purity::Kind::MedianPair { 1 } else { 2 }).collect(), m, 1, "K9");
                    rec.writer.add_f64("K9_certificate_raw", CTX, fl.iter().map(|f| f.raw).collect(), m, 1, "K9");
                    rec.writer.add_f64("K9_certificate_threshold", CTX, fl.iter().map(|f| f.threshold).collect(), m, 1, "K9");
                }
                rec.scalar(CTX, "purity_k", Json::Int(p.k_requested as i64));
                rec.scalar(CTX, "purity_radius", Json::Num(p.radius));
                rec.scalar(CTX, "purity_radius_is_median_of_dist50", Json::Bool(rcompat::quantile::median(&p.dist_k).to_bits() == p.radius.to_bits()));
                let lv: Vec<String> = p.uclust.iter().map(|&c| levels.get(c as usize).cloned().unwrap_or_default()).collect();
                rec.scalar(CTX, "purity_levels", Json::strs(&lv));
                rec.scalar(CTX, "purity_neighbor_lists", Json::Bool(lists && p.neighbor_lists.is_some()));
                rec.scalar(CTX, "purity_mean_neighbors", Json::Num(p.mean_neighbors()));
                rec.scalar(CTX, "purity_search", Json::Str("exhaustive, with knncolle's arithmetic".into()));
                rec.scalar(CTX, "purity_k_used", Json::Int(p.k as i64));
                rec.scalar(CTX, "purity_certificate_flagged", Json::Int(fl.len() as i64));
                rec.scalar(CTX, "purity_certificate_flagged_median_pair", Json::Int(p.certificate.n_flagged_kind(knn::purity::Kind::MedianPair) as i64));
                rec.scalar(CTX, "purity_certificate_flagged_other", Json::Int(p.certificate.n_flagged_kind(knn::purity::Kind::Other) as i64));
            }
        }
        Ok(())
    }

    fn phase(&mut self, name: &str) {
        self.phases.push((name.to_string(), self.start.elapsed().as_secs_f64(), peak_rss_kib()));
    }

}

/// `summary.json`'s `result.silhouette`.
pub fn silhouette_json(s: &Silhouette) -> Json {
    Json::obj(vec![
        ("computed", Json::Bool(s.computed)),
        ("dims", Json::Vector(s.dims.iter().map(|&d| Json::Int(d as i64)).collect())),
        ("n_clusters", Json::Int(s.uclust.len() as i64)),
        ("cluster_var", Json::nums(&s.cluster_var)),
        ("widths_sha256", Json::Str(scio::sha256::hex(&s.width.iter().flat_map(|w| w.to_le_bytes()).collect::<Vec<u8>>()))),
    ])
}

/// The stage sections of `summary.json`'s `result`, each `None` (null) when the run neither made
/// nor was given that stage.
#[derive(Debug, Clone, Default)]
pub struct ResultParts {
    pub sctransform: Option<Json>,
    pub scale_data_sha256: Option<String>,
    pub pca: Option<Json>,
    pub rng_after_sct: Option<String>,
    pub rng_after_pca: Option<String>,
    pub neighbors: Option<Json>,
    pub silhouette: Option<Json>,
    pub purity: Option<Json>,
}

/// `summary.json`'s `result` section: FindClusters' result, then the stages' sections.
pub fn result_sections(r: &FindClusters, p: &ResultParts) -> Json {
    let Json::Object(mut m) = crate::output::result_json(r) else { unreachable!() };
    let opt = |j: &Option<Json>| j.clone().unwrap_or(Json::Null);
    let text = |t: &Option<String>| t.clone().map(Json::Str).unwrap_or(Json::Null);
    m.push(("sctransform".into(), opt(&p.sctransform)));
    m.push(("scale_data_sha256".into(), text(&p.scale_data_sha256)));
    m.push(("pca".into(), opt(&p.pca)));
    m.push(("rng_after_sha256".into(), Json::obj(vec![("SCTransform", text(&p.rng_after_sct)), ("RunPCA", text(&p.rng_after_pca))])));
    m.push(("neighbors".into(), opt(&p.neighbors)));
    m.push(("silhouette".into(), opt(&p.silhouette)));
    m.push(("purity".into(), opt(&p.purity)));
    Json::Object(m)
}

/// The `result` section `scrust cluster --counts` writes for this result: the clustering's numbers
/// (C3h), also for a run that writes no files of its own.
pub fn clustered_result_json(c: &Clustered) -> Json {
    let levels = &c.chain.clusters.seurat_clusters.levels;
    result_sections(
        &c.chain.clusters,
        &ResultParts {
            sctransform: Some(c.sct.summary.clone()),
            scale_data_sha256: Some(c.sct.scale_data_sha256.clone()),
            pca: Some(c.pca.summary.clone()),
            rng_after_sct: Some(rng_digest(&c.sct.rng_exit)),
            rng_after_pca: Some(rng_digest(&c.pca.rng_exit)),
            neighbors: Some(c.neighbors.summary.clone()),
            silhouette: c.chain.silhouette.as_ref().map(silhouette_json),
            purity: c.chain.purity.as_ref().map(|p| purity_json(p, levels, &c.cells)),
        },
    )
}

/// The K10 stage dumps (M13), in the layout of the instrumented R runs' hooks on `correct()`
/// (`validation/R/lib/clustering_hooks.R`): `K10_genes` (the genes it corrects: rows of the counts,
/// 0-based), the scalars the hooks record, and `.Random.seed` at its entry (vst's state after the
/// fits: `correct()` comes before `vst_exit` and draws nothing), placed where R records it.
pub fn record_correct(rec: &mut StageRecorder, genes: &[usize], c: &sctransform::Corrected, rng_exit: &[i32], res_clip: (f64, f64), bin_size: usize) {
    rec.writer.add_i32("K10_genes", CTX, genes.iter().map(|&g| g as i32).collect(), genes.len(), 1, "K10");
    let at = rec.rng.iter().position(|k| k.ctx == CTX && k.label == "vst_exit").unwrap_or(rec.rng.len());
    rec.rng.insert(at, scio::stages::Checkpoint { ctx: CTX.into(), stage: "K10".into(), label: "correct_entry".into(), state: rng_exit.to_vec() });
    let int = |v: usize| Json::Int(v as i64);
    for (k, v) in [
        ("correct_n_genes", int(c.ngenes)),
        ("correct_n_cells", int(c.ncells)),
        ("correct_res_clip_range", Json::nums(&[res_clip.0, res_clip.1])),
        ("correct_residuals_beyond_clip", Json::Int(c.beyond_clip as i64)),
        ("correct_bin_size", int(bin_size)),
        ("correct_y_is_data", Json::Bool(true)),
        ("correct_latent_var", Json::Str("log_umi".into())),
        ("correct_median_log_umi", Json::Num(c.median_log_umi)),
        ("correct_median_is_R_median", Json::Bool(true)),
        ("correct_regressor_row", Json::nums(&[1.0, c.median_log_umi])),
        ("correct_scale_factor", Json::Null),
        ("correct_do_round", Json::Bool(true)),
        ("correct_do_pos", Json::Bool(true)),
        ("vst_umi_corrected_nnz", int(c.nnz())),
    ] {
        rec.scalar(CTX, k, v);
    }
}

/// `summary.json`'s `result.purity`: what was computed, its summary, and the certificate (every
/// flagged pair, with how close it lies to its threshold).
pub fn purity_json(p: &Purity, levels: &[String], barcodes: &[String]) -> Json {
    let num = |v: f64| if v.is_finite() { Json::Num(v) } else { Json::Null };
    let opt = |v: Option<f64>| v.map(num).unwrap_or(Json::Null);
    let c = &p.certificate;
    let mut items = vec![
        ("computed", Json::Bool(p.computed)),
        ("dims", Json::Vector(p.dims.iter().map(|&d| Json::Int(d as i64)).collect())),
        ("k", Json::Int(p.k_requested as i64)),
        ("k_used", Json::Int(p.k as i64)),
        ("weighted", Json::Bool(p.weighted)),
        ("n_clusters", Json::Int(p.uclust.len() as i64)),
        ("levels", Json::strs(&p.uclust.iter().map(|&c| levels.get(c as usize).cloned().unwrap_or_default()).collect::<Vec<_>>())),
    ];
    if p.computed {
        let flags: Vec<Json> = c
            .flags
            .iter()
            .map(|f| {
                let bc = |i: u32| Json::Str(barcodes.get(i as usize).cloned().unwrap_or_default());
                Json::obj(vec![
                    ("step", Json::Str(f.step.name().into())),
                    ("kind", Json::Str(f.kind.name().into())),
                    ("cell", Json::Int(f.i as i64 + 1)),
                    ("other", Json::Int(f.j as i64 + 1)),
                    ("cell_barcode", bc(f.i)),
                    ("other_barcode", bc(f.j)),
                    ("raw", Json::Num(f.raw)),
                    ("threshold", Json::Num(f.threshold)),
                    ("ulps_from_threshold", Json::Num(f.ulps())),
                    ("band_end", Json::Num(f.band)),
                    ("distance_minus_radius", if f.step == knn::purity::Step::Radius { Json::Num(f.raw.sqrt() - p.radius) } else { Json::Null }),
                ])
            })
            .collect();
        let mg = p.margin.as_ref();
        let t2 = p.radius * p.radius;
        items.extend([
            ("radius", Json::Num(p.radius)),
            ("radius_raw", Json::Num(t2)),
            ("mean_neighbors", Json::Num(p.mean_neighbors())),
            ("search", Json::Str("exhaustive, with knncolle's arithmetic (the result is KMKNN's unless the certificate flags a pair)".into())),
            ("purities_sha256", Json::Str(scio::sha256::hex(&p.purity.iter().flat_map(|w| w.to_le_bytes()).collect::<Vec<u8>>()))),
            (
                "certificate",
                Json::obj(vec![
                    ("flagged_pairs", Json::Int(c.n_flagged() as i64)),
                    ("flagged_kth_distance", Json::Int(c.n_flagged_step(knn::purity::Step::KthDistance) as i64)),
                    ("flagged_radius", Json::Int(c.n_flagged_step(knn::purity::Step::Radius) as i64)),
                    ("flagged_median_pair", Json::Int(c.n_flagged_kind(knn::purity::Kind::MedianPair) as i64)),
                    ("flagged_other", Json::Int(c.n_flagged_kind(knn::purity::Kind::Other) as i64)),
                    (
                        "treatment",
                        Json::Str("reported, not failing: the exhaustive result is kept (M12's decision); a median pair lies on the radius by construction, and R's KMKNN kept every one M12 measured".into()),
                    ),
                    ("flagged_cells", Json::Int({
                        let mut v: Vec<u32> = c.flags.iter().flat_map(|f| [f.i, f.j]).collect();
                        v.sort_unstable();
                        v.dedup();
                        v.len() as i64
                    })),
                    ("pairs", Json::List(flags)),
                    ("dims", mg.map(|m| Json::Int(m.dims as i64)).unwrap_or(Json::Null)),
                    ("gamma", mg.map(|m| Json::Num(m.gamma)).unwrap_or(Json::Null)),
                    ("eps", mg.map(|m| Json::Num(m.eps)).unwrap_or(Json::Null)),
                    ("kappa", mg.map(|m| Json::Num(m.kappa)).unwrap_or(Json::Null)),
                    ("bound", mg.map(|m| Json::Num(m.bound)).unwrap_or(Json::Null)),
                    ("radius_band_raw", num(c.radius_band)),
                    ("radius_band_ulps", num(c.radius_band / knn::purity::ulp(t2.max(f64::MIN_POSITIVE)))),
                    ("radius_gap_below_raw", opt(c.radius_gap_below)),
                    ("radius_gap_below_ulps", opt(c.radius_gap_below.map(|g| g / knn::purity::ulp(t2.max(f64::MIN_POSITIVE))))),
                    ("radius_gap_above_raw", opt(c.radius_gap_above)),
                    ("kth_band_max_raw", num(c.kth_band_max)),
                    ("kth_band_min_raw", num(c.kth_band_min)),
                    ("kth_gap_ratio", opt(c.kth_gap_ratio)),
                ]),
            ),
        ]);
    }
    Json::obj(items)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r_s_rng_digest() {
        // digest::digest("1,2,3", algo = "sha256", serialize = FALSE)
        assert_eq!(rng_digest(&[1, 2, 3]), scio::sha256::hex(b"1,2,3"));
    }
}

#[cfg(test)]
mod metadata_description_tests {
    use super::metadata_description;

    #[test]
    fn earlier_outputs_keep_their_text_and_size_factor_is_named() {
        // the texts the binaries before this change wrote, without --log-norm-counts
        assert_eq!(
            metadata_description(false, false),
            "one row per cell, in the counts' column order: barcode, nCount_RNA, nFeature_RNA, nCount_SCT and nFeature_SCT (with --export), each res. column, seurat_clusters, silhouette_width, silhouette_other, neighborhood_purity, purity_maximum, then --metadata's columns; Seurat's meta.data"
        );
        assert_eq!(
            metadata_description(true, false),
            "one row per cell, in the counts' column order: barcode, nCount_RNA, nFeature_RNA, percent.mt (PercentageFeatureSet of the mitochondrial features; summary.json's result.sctransform.percent_mt says which), nCount_SCT and nFeature_SCT (with --export), each res. column, seurat_clusters, silhouette_width, silhouette_other, neighborhood_purity, purity_maximum, then --metadata's columns; Seurat's meta.data"
        );
        let d = metadata_description(true, true);
        assert!(d.contains("purity_maximum, sizeFactor (scuttle's librarySizeFactors(), centred to mean 1; --log-norm-counts), then --metadata's columns"));
    }
}
