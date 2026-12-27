//! CellBender's CPU random streams (docs/PLAN.md H2), seeded with `consts.RANDOM_SEED` = 1234 by
//! `pyro.set_rng_seed`:
//!
//! - numpy 1.21.6's legacy `RandomState` (`np.random.*`): MT19937 seeded by `init_genrand`, `rand`
//!   (`random_sample`: 53 bits from two outputs), `shuffle` of a 1-d array (Fisher-Yates from the top with
//!   `random_interval`), and `choice(a, size, replace=True)` (`randint(0, len(a), size)`: masked rejection on
//!   32-bit outputs, `random_bounded_uint64_fill` with `use_masked`);
//! - torch 1.13.1's CPU generator (`at::mt19937`, seeded the same way) and its `uniform_` on float32
//!   tensors (`uniform_real_distribution<float>`: 24 bits of one output, `x * (to - from) + from` in float),
//!   with which `nn.Linear` initialises its weight (Kaiming-uniform, `a = sqrt(5)`) and bias.
//!
//! Sources: numpy v1.21.6 `numpy/random/mtrand.pyx`, `_mt19937.pyx`, `src/mt19937/mt19937.c`,
//! `src/distributions/distributions.c`; torch v1.13.1 `aten/src/ATen/core/MT19937RNGEngine.h`,
//! `core/DistributionsHelper.h`, `core/TransformationHelper.h`, `native/cpu/DistributionTemplates.h`,
//! `torch/nn/modules/linear.py`, `torch/nn/init.py` (numpy and torch: BSD-3-Clause).

/// MT19937 with its state visible, so that it can be compared with numpy's `get_state()` and torch's
/// `get_rng_state()`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mt19937 {
    pub key: [u32; 624],
    pub pos: usize,
}

impl Mt19937 {
    /// `init_genrand(seed)`: numpy's `mt19937_seed` and torch's `mt19937(seed)`.
    pub fn new(seed: u32) -> Mt19937 {
        let mut key = [0u32; 624];
        key[0] = seed;
        for i in 1..624 {
            key[i] = 1812433253u32.wrapping_mul(key[i - 1] ^ (key[i - 1] >> 30)).wrapping_add(i as u32);
        }
        Mt19937 { key, pos: 624 }
    }

    fn generate(&mut self) {
        const UPPER: u32 = 0x8000_0000;
        const LOWER: u32 = 0x7fff_ffff;
        const A: u32 = 0x9908_b0df;
        for k in 0..624 {
            let y = (self.key[k] & UPPER) | (self.key[(k + 1) % 624] & LOWER);
            let mut v = self.key[(k + 397) % 624] ^ (y >> 1);
            if y & 1 != 0 {
                v ^= A;
            }
            self.key[k] = v;
        }
        self.pos = 0;
    }

    pub fn next_u32(&mut self) -> u32 {
        if self.pos >= 624 {
            self.generate();
        }
        let mut y = self.key[self.pos];
        self.pos += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }
}

/// numpy's legacy `RandomState`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NumpyRandom {
    pub mt: Mt19937,
}

impl NumpyRandom {
    /// `np.random.seed(seed)` for an integer seed.
    pub fn new(seed: u32) -> NumpyRandom {
        NumpyRandom { mt: Mt19937::new(seed) }
    }

    /// `mt19937_next_double`: one `random_sample()` draw in [0, 1).
    pub fn next_double(&mut self) -> f64 {
        let a = (self.mt.next_u32() >> 5) as f64;
        let b = (self.mt.next_u32() >> 6) as f64;
        (a * 67108864.0 + b) / 9007199254740992.0
    }

    /// `np.random.rand(n)`.
    pub fn rand(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.next_double()).collect()
    }

    /// `random_interval(max)`: uniform on 0..=max by masked rejection.
    pub fn random_interval(&mut self, max: u64) -> u64 {
        if max == 0 {
            return 0;
        }
        let mut mask = max;
        mask |= mask >> 1;
        mask |= mask >> 2;
        mask |= mask >> 4;
        mask |= mask >> 8;
        mask |= mask >> 16;
        mask |= mask >> 32;
        if max <= 0xffff_ffff {
            loop {
                let v = (self.mt.next_u32() as u64) & mask;
                if v <= max {
                    return v;
                }
            }
        } else {
            loop {
                let hi = self.mt.next_u32() as u64;
                let lo = self.mt.next_u32() as u64;
                let v = ((hi << 32) | lo) & mask;
                if v <= max {
                    return v;
                }
            }
        }
    }

    /// `np.random.shuffle(x)` of a 1-d array: for i from n-1 down to 1, swap x[i] with x[random_interval(i)].
    pub fn shuffle<T>(&mut self, x: &mut [T]) {
        let n = x.len();
        for i in (1..n).rev() {
            let j = self.random_interval(i as u64) as usize;
            x.swap(i, j);
        }
    }

    /// `randint(0, high, size)` (int64, legacy): `random_bounded_uint64_fill(off=0, rng=high-1, use_masked)`.
    pub fn randint_below(&mut self, high: u64, size: usize) -> Vec<u64> {
        assert!(high > 0, "randint: high must be positive");
        let rng = high - 1;
        let mut out = Vec::with_capacity(size);
        if rng == 0 {
            out.resize(size, 0);
        } else if rng <= 0xffff_ffff {
            if rng == 0xffff_ffff {
                for _ in 0..size {
                    out.push(self.mt.next_u32() as u64);
                }
            } else {
                let mut mask = rng as u32;
                mask |= mask >> 1;
                mask |= mask >> 2;
                mask |= mask >> 4;
                mask |= mask >> 8;
                mask |= mask >> 16;
                for _ in 0..size {
                    let v = loop {
                        let v = self.mt.next_u32() & mask;
                        if (v as u64) <= rng {
                            break v;
                        }
                    };
                    out.push(v as u64);
                }
            }
        } else {
            for _ in 0..size {
                out.push(self.random_interval(rng));
            }
        }
        out
    }

    /// `np.random.choice(a, size, replace=True)` without `p`: `a[randint(0, len(a), size)]`.
    pub fn choice_replace<T: Copy>(&mut self, a: &[T], size: usize) -> Vec<T> {
        if size == 0 {
            return Vec::new();
        }
        self.randint_below(a.len() as u64, size).into_iter().map(|i| a[i as usize]).collect()
    }
}

/// torch's CPU generator.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TorchCpu {
    pub mt: Mt19937,
    pub seed: u64,
}

impl TorchCpu {
    /// `torch.manual_seed(seed)`.
    pub fn new(seed: u64) -> TorchCpu {
        TorchCpu { mt: Mt19937::new(seed as u32), seed }
    }

    /// `uniform_real_distribution<float>(from, to)` on one 32-bit output: `(v & (2^24 - 1)) * 2^-24`, then
    /// `x * (to - from) + from`, all in float. `fma` contracts the last step to one fused multiply-add, as
    /// a compiler may do in torch's vectorised CPU build.
    pub fn uniform_f32(&mut self, from: f32, to: f32, fma: bool) -> f32 {
        let v = self.mt.next_u32();
        let x = (v & 0x00ff_ffff) as f32 * (1.0f32 / 16777216.0);
        if fma {
            x.mul_add(to - from, from)
        } else {
            x * (to - from) + from
        }
    }

    /// `tensor.uniform_(-bound, bound)` on `n` float32 elements in order; `bound` is a Python float, cast to
    /// float by the kernel.
    pub fn uniform_fill(&mut self, n: usize, from: f64, to: f64, fma: bool) -> Vec<f32> {
        let (f, t) = (from as f32, to as f32);
        (0..n).map(|_| self.uniform_f32(f, t, fma)).collect()
    }

    /// `nn.Linear(in_features, out_features)`'s `reset_parameters`: the weight `[out, in]` row-major, then the
    /// bias `[out]`.
    pub fn linear(&mut self, in_features: usize, out_features: usize, fma: bool) -> (Vec<f32>, Vec<f32>) {
        let fan_in = in_features as f64;
        // kaiming_uniform_(w, a=sqrt(5)): gain = sqrt(2 / (1 + a^2)), std = gain / sqrt(fan_in),
        // bound = sqrt(3) * std; Python floats.
        let a = 5f64.sqrt();
        let gain = (2.0 / (1.0 + a.powi(2))).sqrt();
        let std = gain / fan_in.sqrt();
        let bound = 3f64.sqrt() * std;
        let w = self.uniform_fill(in_features * out_features, -bound, bound, fma);
        let bb = if in_features > 0 { 1.0 / fan_in.sqrt() } else { 0.0 };
        let b = self.uniform_fill(out_features, -bb, bb, fma);
        (w, b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mt19937_reference_output() {
        // The 10000th output of the standard's default-seeded mt19937 is 4123659995.
        let mut g = Mt19937::new(5489);
        let mut v = 0;
        for _ in 0..10000 {
            v = g.next_u32();
        }
        assert_eq!(v, 4123659995);
    }

    #[test]
    fn numpy_seed_1234() {
        // np.random.seed(1234); np.random.rand(3) = [0.1915194503788923, 0.6221087710398319, 0.4377277390071145]
        let mut r = NumpyRandom::new(1234);
        let v = r.rand(3);
        assert_eq!(v, vec![0.1915194503788923, 0.6221087710398319, 0.4377277390071145]);
    }
}
