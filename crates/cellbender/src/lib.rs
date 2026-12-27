//! CellBender 0.3.2's `remove-background` (docs/PLAN.md Part H), ported milestone by milestone.
//!
//! - M48: the speed probe P4, [`probe`].
//! - M49: reading, the priors and the trimming ([`dataset`]), numpy's and torch's CPU streams ([`rng`],
//!   [`loaders`]), the initial weights ([`weights`]), on numpy's numerics ([`npmath`], [`npsort`],
//!   [`npnum`]); checked against CellBender's dumps by [`validate`].

pub mod dataset;
pub mod loaders;
pub mod npmath;
pub mod npnum;
pub mod npsort;
pub mod probe;
pub mod rng;
pub mod validate;
pub mod weights;
