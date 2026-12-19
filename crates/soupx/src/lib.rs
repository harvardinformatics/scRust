//! SoupX 1.6.2 (Matthew Young; GPL-2), as the workflow's `soupx.R` calls it, ported (docs/PLAN.md Part G).
//! This crate is GPL-2.0-only (G-1) and links only GPL-2-compatible crates: `nmath` (R's distributions,
//! random numbers and long-double arithmetic), `rcollate` (R's collation through ICU) and `scio`.
//!
//! - [`profile`]: the soup profile (`estimateSoup`), streamed from the raw matrix, and the cells' totals;
//! - [`markers`]: `quickMarkers` and `autoEstCont`'s marker filter;
//! - [`estimate`]: `autoEstCont`: the cluster sums, `estimateNonExpressingCells`, the estimates, the
//!   posterior, `rho`, and `setContaminationFraction` with the workflow's fallback to `forceAccept`.
//!
//! M43 ports these (S1-S2); the correction (`adjustCounts`) and the command are M44's.

pub mod adjust;
pub mod estimate;
pub mod markers;
pub mod output;
pub mod profile;
pub mod run;
