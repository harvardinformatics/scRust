//! dqrng 0.3.2's seeds, as DropletUtils 1.30.0 uses them (docs/PLAN.md E1 step 5, E2; milestone M28, stage
//! R0):
//!
//! - [`generate_seed_vectors`]: `generateSeedVectors(nseeds, nwords)` (src/generateSeedVectors.cpp), each word
//!   `R_random_int()` (inst/include/R_randgen.h): `R_unif_index(4294967296)` from R's stream, then the
//!   unsigned value reinterpreted as a signed `int`. With `sample.kind = "Rejection"` each word takes three
//!   uniforms (`rbits(32)`);
//! - [`convert_seed_u64`]: `convert_seed<uint64_t>(const int*, size_t)` (inst/include/convert_seed.h), the
//!   words joined most significant first, with its range checks.

use crate::rng::RRng;
use std::fmt;

/// `R_random_u32()`: `R_unif_index(4294967296)`, set to 0 if it reaches the limit, cast to `uint32_t`.
pub fn r_random_u32(rng: &mut RRng) -> u32 {
    const UPPER_LIMIT: f64 = 4294967296.0;
    let mut val = rng.unif_index(UPPER_LIMIT);
    if val >= UPPER_LIMIT {
        val = 0.0;
    }
    val as u32
}

/// `R_random_int()`: the `uint32_t` as R's `int` (values above `INT_MAX` wrap to negative ones, so
/// 2147483648 gives `NA_integer_`).
pub fn r_random_int(rng: &mut RRng) -> i32 {
    let sampled = r_random_u32(rng);
    const MAX_INT: u32 = 2147483647;
    if sampled <= MAX_INT {
        return sampled as i32;
    }
    const MAX_UINT: u32 = u32::MAX;
    -((MAX_UINT - sampled) as i32) - 1
}

/// `generateSeedVectors(nseeds, nwords)`: `nseeds` vectors of `nwords` words, drawn in order.
pub fn generate_seed_vectors(rng: &mut RRng, nseeds: usize, nwords: usize) -> Vec<Vec<i32>> {
    (0..nseeds).map(|_| (0..nwords).map(|_| r_random_int(rng)).collect()).collect()
}

/// `convert_seed`'s errors (`std::out_of_range` in C++): the words imply a value beyond `uint64_t`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SeedError {
    /// "vector implies an out-of-range seed"
    OutOfRange,
}

impl fmt::Display for SeedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SeedError::OutOfRange => write!(f, "vector implies an out-of-range seed"),
        }
    }
}

impl std::error::Error for SeedError {}

/// `convert_seed_internal<uint64_t, int, 32>`: each word cast to `unsigned int`, the sum shifted left by 32
/// and or-ed with it. `UIN_size` (32) is not above `OUT_size` (64) or `SHIFT` (32), so only the overflow
/// checks apply.
pub fn convert_seed_u64(seeds: &[i32]) -> Result<u64, SeedError> {
    const SHIFT: u32 = 32;
    const UPPER: u64 = u64::MAX;
    const LEFT_UPPER: u64 = UPPER >> SHIFT;
    let mut sum: u64 = 0;
    for &s in seeds {
        let current = s as u32 as u64;
        if LEFT_UPPER < sum {
            return Err(SeedError::OutOfRange);
        }
        sum <<= SHIFT;
        if UPPER - current < sum {
            return Err(SeedError::OutOfRange);
        }
        sum |= current;
    }
    Ok(sum)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn words_most_significant_first() {
        assert_eq!(convert_seed_u64(&[]), Ok(0));
        assert_eq!(convert_seed_u64(&[1, 2]), Ok((1 << 32) | 2));
        assert_eq!(convert_seed_u64(&[-1, -1]), Ok(u64::MAX));
        assert_eq!(convert_seed_u64(&[i32::MIN]), Ok(1 << 31));
        assert_eq!(convert_seed_u64(&[0, 1, 2]), Ok((1 << 32) | 2));
        assert_eq!(convert_seed_u64(&[1, 0, 0]), Err(SeedError::OutOfRange));
    }
}
