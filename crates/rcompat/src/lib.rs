//! R-compatible random numbers and R arithmetic semantics (docs/PLAN.md A5; milestone M1).
//!
//! Exact agreement with R depends on copying R's behaviour in a few places. Each piece here is a
//! port of R 4.5.3's own code (the sources fetched by `third_party/fetch_sources.sh`), tested bit
//! for bit against vectors that R generates (`validation/R/rcompat_vectors.R`, fixtures in
//! `tests/fixtures/rcompat/`):
//!
//! - [`RRng`]: R's Mersenne-Twister stream, including `set.seed`'s initial scrambling and
//!   `unif_rand`'s fixup, `R_unif_index` with `sample.kind = "Rejection"`, and `.Random.seed`
//!   import and export. One generator is passed explicitly (`&mut RRng`) through every call, like
//!   R's single global stream;
//! - [`sample`]: `sample()` and `sample.int()` with and without replacement, with and without
//!   weights (`revsort`, Walker's alias method, `ProbSampleNoReplace`), and the hash-based
//!   algorithm R switches to above 1e7 elements;
//! - [`normal`]: `qnorm` (AS 241 and R's extreme-tail formulas) and `rnorm` by inversion;
//! - [`summary`]: `sum()` and `mean()` in 80-bit long double, two-pass `var()` and `sd()`, all
//!   through the exact x87 emulation in [`ldouble`];
//! - [`arith`]: `round()` half to even and `round(x, digits)`, `^` (`x^2` is `x*x`, the rest is
//!   glibc's `pow` with R's special cases), and `seq()` by step and by length;
//! - [`order`]: stable `order()`, ties to the lower index in both directions;
//! - [`format`]: numbers as `as.character()` and `paste()` write them (15 significant digits,
//!   fixed or scientific: `5e-04` but `0.001`);
//! - [`strtod`]: R's own decimal parser (`R_strtod`, not correctly rounded) and `as.numeric()`
//!   of strings;
//! - [`fft`]: `fft()`, Singleton's mixed-radix transform, as R computes it;
//! - [`normal::dnorm`] and [`approx`]: `dnorm()`, and `approx()`/`approxfun()` interpolation;
//! - [`blas`]: the conda env's OpenBLAS through FFI (`dgemm`, `dgemv`, `ddot`, `dnrm2`) and R's
//!   `tcrossprod`, so products round exactly as R's do on the same kernel (M4); R's `%*%`
//!   (`matprod`) and `La.svd` (LAPACK `dgesdd` with R's workspace query), the OpenBLAS core
//!   name and thread count (M5);
//! - [`quantile`]: `quantile(type = 7)`, `IQR`, `median`, `mad` (M4);
//! - [`density`]: `density()` with `bw = "nrd"` and its binning (M4);
//! - [`gamma`]: R's `lgammafn`, `digamma`, `trigamma`, and glibc's `lgamma` (M4);
//! - [`port`]: `nlminb()`, R's PORT library (`DRMNHB` and its call tree) (M4);
//! - [`matrixstats`]: matrixStats' `rowMeans2`, `colMeans2`, `rowVars`, `weightedMedian`, and
//!   R's `R_qsort_I` (M4);
//! - [`linpack`]: R's LINPACK QR (`dqrdc2`, `dqrsl`) as `lm()` makes it and `qr.resid()` applies
//!   it, through OpenBLAS's `dnrm2`, `dscal`, `ddot` and `daxpy` (M15b: SCTransform's
//!   `vars.to.regress`);
//! - scDblFinder's primitives (M19; Q0 in `crates/rcompat/tests/q0_vectors.rs` and `q0_pbinom.rs`,
//!   vectors from `validation/R/q0_vectors.R` and `validation/cxx/q0_std_vectors.cc`):
//!   [`exponential`] (`exp_rand`, `rexp`), [`poisson`] (`rpois`, with the state R keeps between calls),
//!   [`binom`] and [`toms708`] (`pbinom` through `pbeta` and TOMS 708's `bratio`), and [`cxx`]
//!   (libstdc++'s `std::mt19937`, `generate_canonical`, `bernoulli_distribution`, and `fixed` output of
//!   doubles, as the installed xgboost uses them);
//! - emptyDrops' primitives (M28; R0 in `crates/rcompat/tests/r0_vectors.rs` and `r0_emptydrops.rs`, vectors
//!   from `validation/R/r0_vectors.R` and `validation/cxx/r0_boost_vectors.cc`): [`dqrng`]
//!   (`generateSeedVectors` and `convert_seed`), [`pcg`] (dqrng's `pcg32`), [`boost`] (Boost.Random 1.90's
//!   `uniform_int_distribution`, `uniform_01` and `discrete_distribution`'s alias table), [`padjust`]
//!   (`p.adjust("BH")`), [`findinterval`] (`findInterval`), [`rle`], and [`order::order_int_f64`] (`order` by
//!   an integer and a double key);
//! - emptyDrops' deterministic stages (M29): [`summary::cumsum`] (`cumsum()` in long double, for
//!   `barcodeRanks`' distances along the curve).
//! - decontX's primitives (M34; X0 in `crates/rcompat/tests/x0_vectors.rs` and `x0_decontx.rs`, vectors from
//!   `validation/R/x0_vectors.R`): [`beta`] (`rbeta`, Cheng's BB and BC, with the state R keeps between
//!   calls), [`dirichlet`] (MCMCprecision's `fit_dirichlet`, `dirichlet_fp` and `inv_digamma`), [`rcpp`]
//!   (Rcpp sugar's `double` `sum`, `max`, `colSums` and `rowSums`), and base R's long-double
//!   [`summary::row_sums`], [`summary::col_sums`] and [`summary::col_means`].
//!
//! Since M42 the modules R's own code gives ([`rng`], [`normal`], [`summary`], [`ldouble`], [`arith`],
//! [`order`], [`padjust`], [`quantile`], [`gamma`], [`nbinom`], [`toms708`], [`binom`], [`libm`]) live in
//! the crate `nmath` (GPL-2.0-or-later, Part G's licence route) and are re-exported here unchanged.
//!
//! Indices are 0-based throughout (R's minus one). Functions that call the C math library ([`libm`])
//! use the system glibc, as R does.

pub mod approx;
pub mod bandwidth;
pub mod beta;
pub mod boost;
pub mod blas;
pub mod cxx;
pub mod density;
pub mod dirichlet;
pub mod dqrng;
pub mod exponential;
pub mod fft;
pub mod findinterval;
pub mod format;
pub mod linpack;
pub mod matrixstats;
pub mod optimize;
pub mod pcg;
pub mod poisson;
pub mod port;
mod powl10;
pub mod rcpp;
pub mod rle;
pub mod sample;
pub mod smooth;
pub mod strtod;
pub mod zeroin;

// R's own random numbers, distributions and long-double arithmetic: the crate nmath since M42
// (GPL-2.0-or-later, for scrust-soupx), re-exported so that every path stays `rcompat::<module>`.
pub use nmath::{arith, binom, gamma, ldouble, libm, nbinom, normal, order, padjust, quantile, rng, summary, toms708};

pub use arith::{r_pow, round, round_digits, seq_by, seq_length_out};
pub use format::as_character;
pub use ldouble::F80;
pub use normal::{dnorm, qnorm, rnorm};
pub use order::order;
pub use rng::RRng;
pub use sample::{sample_int, sample_int_weighted};
pub use strtod::{as_numeric, r_strtod};
pub use summary::{is_na, mean, sd, sum, var, NA_REAL};
