//! CellBender 0.3.2's `remove-background` (docs/PLAN.md Part H), ported milestone by milestone.
//!
//! - M48: the speed probe P4, [`probe`].
//! - M49: reading, the priors and the trimming ([`dataset`]), numpy's and torch's CPU streams ([`rng`],
//!   [`loaders`]), the initial weights ([`weights`]), on numpy's numerics ([`npmath`], [`npsort`],
//!   [`npnum`]); checked against CellBender's dumps by [`validate`].
//! - M50: the estimator from CellBender's posterior ([`estimate`]), the outputs and the count data
//!   out ([`outputs`]), its `.h5` files as PyTables writes them ([`pytables`]); checked by [`validate`].

pub mod dataset;
pub mod draws;
pub mod estimate;
pub mod loaders;
pub mod model;
pub mod npmath;
pub mod npnum;
pub mod npsort;
pub mod optim;
pub mod outputs;
pub mod par;
pub mod probe;
pub mod pytables;
pub mod rng;
pub mod train;
pub mod validate;
pub mod weights;
