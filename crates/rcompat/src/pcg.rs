//! `pcg32`, as dqrng 0.3.2's `pcg_random.hpp` defines it (`pcg_engines::setseq_xsh_rr_64_32`): a 64-bit LCG
//! with a selectable stream, the XSH RR output function on the state *before* each step
//! (`output_previous`), 32-bit outputs (docs/PLAN.md E1 step 5; milestone M28, stage R0). This is the engine
//! DropletUtils 1.30.0's `montecarlo_pval` makes for each iteration: `pcg32(convert_seed<uint64_t>(seed),
//! stream)` ([`crate::dqrng::convert_seed_u64`]).
//!
//! Ported statement by statement from `pcg_random.hpp` (Melissa O'Neill, Apache-2.0 or MIT): `engine`'s
//! constructor with a stream (`specific_stream`: `inc = (stream << 1) | 1`, then `state = bump(seed + inc)`),
//! `bump`, `base_generate0` and `xsh_rr_mixin::output` for `xtype = uint32_t`, `itype = uint64_t`.

use crate::boost::Engine32;

/// The LCG multiplier, `default_multiplier<uint64_t>`.
const MULTIPLIER: u64 = 6364136223846793005;

/// `pcg32`: the state and the stream's increment (always odd).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Pcg32 {
    state: u64,
    inc: u64,
}

impl Pcg32 {
    /// `pcg32(state, stream_seed)`: `inc_ = (stream_seed << 1) | 1`, then `state_ = bump(state + inc_)`.
    pub fn new(seed: u64, stream: u64) -> Pcg32 {
        let inc = (stream << 1) | 1;
        let mut g = Pcg32 { state: 0, inc };
        g.state = g.bump(seed.wrapping_add(inc));
        g
    }

    /// The engine DropletUtils makes for one iteration: `pcg32(convert_seed<uint64_t>(seeds), stream)`, where
    /// the stream is an R integer converted to `uint64_t` (a negative one sign-extends, as in C++).
    pub fn from_r(seeds: &[i32], stream: i32) -> Result<Pcg32, crate::dqrng::SeedError> {
        let seed = crate::dqrng::convert_seed_u64(seeds)?;
        Ok(Pcg32::new(seed, stream as i64 as u64))
    }

    fn bump(&self, state: u64) -> u64 {
        state.wrapping_mul(MULTIPLIER).wrapping_add(self.inc)
    }

    /// The internal state and increment (for checks).
    pub fn state(&self) -> (u64, u64) {
        (self.state, self.inc)
    }

    /// `operator()()`: `output(base_generate0())`, the output of the state before the step.
    #[inline]
    pub fn next_u32(&mut self) -> u32 {
        let old = self.state;
        self.state = self.bump(self.state);
        output(old)
    }
}

impl Engine32 for Pcg32 {
    #[inline]
    fn next_u32(&mut self) -> u32 {
        Pcg32::next_u32(self)
    }
}

/// `xsh_rr_mixin<uint32_t, uint64_t>::output`: bits 64, xtypebits 32, sparebits 32, opbits 5, amplifier 0,
/// mask 31, topspare 5, bottomspare 27, xshift 18; `rotr` of the 32-bit result by the top five bits.
#[inline]
fn output(internal: u64) -> u32 {
    const BITS: u32 = 64;
    const OPBITS: u32 = 5;
    const MASK: u32 = (1 << OPBITS) - 1;
    const BOTTOMSPARE: u32 = 27;
    const XSHIFT: u32 = 18;
    let rot = ((internal >> (BITS - OPBITS)) as u32) & MASK;
    let amprot = rot & MASK; // amplifier 0
    let internal = internal ^ (internal >> XSHIFT);
    let result = (internal >> BOTTOMSPARE) as u32;
    result.rotate_right(amprot)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// O'Neill's reference: pcg32 seeded with (42, 54) gives 0xa15c02b7 0x7b47f409 0xba1d3330 ...
    /// (pcg-c-basic's pcg32-demo; the same engine).
    #[test]
    fn reference_demo() {
        let mut g = Pcg32::new(42, 54);
        let want = [0xa15c02b7u32, 0x7b47f409, 0xba1d3330, 0x83d2f293, 0xbfa4784b, 0xcbed606e];
        for w in want {
            assert_eq!(g.next_u32(), w);
        }
    }
}
