//! R's random numbers, distributions and long-double arithmetic, as R 4.5.3 computes them
//! (docs/PLAN.md A5, G3; milestone M42).
//!
//! These modules were `rcompat`'s until M42, which moved them here so that they can be licensed
//! GPL-2.0-or-later (G-1): every one is a port of R's own code (GPL-2 | GPL-3: `src/nmath/`,
//! `src/main/`, `src/library/`), of glibc's (LGPL-2.1-or-later), or scRust's own (the x87 long-double
//! emulation), and none depends on the GPL-3 or AGPL-3 modules that stay in `rcompat`. `rcompat`
//! re-exports them all, so `rcompat::rng::RRng` and the other paths are unchanged; the GPL-2-only
//! `scrust-soupx` (Part G) links this crate and not `rcompat`.
//!
//! - [`rng`]: R's Mersenne-Twister stream (`set.seed`, `unif_rand`, `R_unif_index`);
//! - [`normal`]: `qnorm`, `rnorm` by inversion, `dnorm`;
//! - [`summary`] and [`ldouble`]: `sum()`, `mean()`, `var()`, `cumsum()`, `rowSums()` and the rest in
//!   80-bit long double, through the exact x87 emulation;
//! - [`arith`]: `round()`, `^`, `seq()`;
//! - [`order`], [`padjust`], [`quantile`]: `order()`, `p.adjust("BH")`, `quantile(type = 7)`;
//! - [`gamma`], [`nbinom`], [`toms708`], [`binom`]: the gamma function family, `dnbinom` with
//!   `dbinom_raw`, `stirlerr` and `bd0`, TOMS 708's `bratio`, `pbinom` and `pbeta`;
//! - [`libm`]: glibc's math functions, called directly;
//! - SoupX's primitives (M42, S0 in `crates/nmath/tests/s0_vectors.rs`, vectors from
//!   `validation/R/s0_vectors.R`): [`gammadist`] (`dgamma`, `pgamma`, `ppois`, `qgamma`, `dpois_raw` with
//!   `ebd0`), [`hyper`] (`dbinom_raw`, `dhyper`, `phyper` with its long-double `pdhyper`), [`pnorm`],
//!   [`rbinom`] (with nmath's state between calls) and [`which`] (`which.max`, `which.min`).
//!
//! Indices are 0-based throughout (R's minus one).

pub mod arith;
pub mod binom;
pub mod gamma;
pub mod gammadist;
pub mod hyper;
pub mod ldouble;
pub mod libm;
pub mod nbinom;
pub mod normal;
pub mod order;
pub mod padjust;
pub mod pnorm;
pub mod quantile;
pub mod rbinom;
pub mod rng;
pub mod summary;
pub mod toms708;
pub mod which;
