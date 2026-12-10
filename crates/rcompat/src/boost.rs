//! Boost.Random 1.90 (BH 1.90.0-1) as DropletUtils 1.30.0's `montecarlo_pval` uses it on a 32-bit engine
//! (docs/PLAN.md E1 step 5; milestone M28, stage R0), each translated statement by statement:
//!
//! - [`uniform_int`]: `uniform_int_distribution<int>(min, max)(eng)`, i.e. `detail::generate_uniform_int` for
//!   an integral engine (boost/random/uniform_int_distribution.hpp), with `detail::subtract` and
//!   `detail::add` (detail/signed_unsigned_tools.hpp). On a full 32-bit engine only three of its branches
//!   can be reached: an empty range, a range as wide as the engine's, and the bucketing loop that rejects
//!   the outputs past the last whole bucket;
//! - [`uniform_01`]: `uniform_01<double>()(eng)`, i.e. `detail::new_uniform_01<double>` (boost/random/
//!   uniform_01.hpp): the output times `1 / (2^32 - 1 + 1)`, redrawn if it reaches 1 (it never does);
//! - [`DiscreteDistribution`]: `discrete_distribution<int, double>` built from weights
//!   (boost/random/discrete_distribution.hpp): `real_alias_table`'s `init_average` and `normalize`, the
//!   construction of Walker's alias table with its below- and above-average lists, and `operator()`: a
//!   `uniform_int` over the bins, then a `uniform_01`, then the bin or its alias.
//!
//! The engine is any [`Engine32`] (`min() = 0`, `max() = 2^32 - 1`), such as [`crate::pcg::Pcg32`].

/// A random-number engine with 32-bit outputs over the whole range (`min() == 0`, `max() == u32::MAX`).
pub trait Engine32 {
    fn next_u32(&mut self) -> u32;
}

/// `detail::subtract<int>()(x, y)` with `x >= y`: the difference as `unsigned int`.
#[inline]
fn subtract_signed(x: i32, y: i32) -> u32 {
    if y >= 0 {
        return (x as u32).wrapping_sub(y as u32);
    }
    if x >= 0 {
        return (x as u32).wrapping_add((-(y + 1)) as u32).wrapping_add(1);
    }
    (x - y) as u32
}

/// `detail::add<unsigned int, int>()(x, y)`: `x + y` as `int`, for a result known to be representable.
#[inline]
fn add_signed(x: u32, y: i32) -> i32 {
    if y >= 0 {
        return (x as i32).wrapping_add(y);
    }
    if x > (-(y + 1)) as u32 {
        return x.wrapping_sub((-(y + 1)) as u32).wrapping_sub(1) as i32;
    }
    (x as i32).wrapping_add(y)
}

/// `uniform_int_distribution<int>(min_value, max_value)(eng)` on a 32-bit engine (`generate_uniform_int`,
/// integral engine). Requires `min_value <= max_value`.
pub fn uniform_int<E: Engine32 + ?Sized>(eng: &mut E, min_value: i32, max_value: i32) -> i32 {
    debug_assert!(min_value <= max_value);
    let range: u32 = subtract_signed(max_value, min_value);
    let bmin: u32 = 0;
    let brange: u32 = u32::MAX; // subtract<uint32_t>(max, min)

    if range == 0 {
        min_value
    } else if brange == range {
        let v = eng.next_u32().wrapping_sub(bmin);
        add_signed(v, min_value)
    } else {
        // brange > range (brange < range cannot happen: range_type is 32 bits)
        let mut bucket_size: u32;
        if brange == u32::MAX {
            bucket_size = brange / (range + 1);
            if brange % (range + 1) == range {
                bucket_size += 1;
            }
        } else {
            bucket_size = (brange + 1) / (range + 1);
        }
        loop {
            let mut result = eng.next_u32().wrapping_sub(bmin);
            result /= bucket_size;
            if result <= range {
                return add_signed(result, min_value);
            }
        }
    }
}

/// `uniform_01<double>()(eng)` (`new_uniform_01<double>`) on a 32-bit engine.
pub fn uniform_01<E: Engine32 + ?Sized>(eng: &mut E) -> f64 {
    loop {
        let factor = 1.0 / ((u32::MAX - 0) as f64 + 1.0);
        let result = (eng.next_u32() - 0) as f64 * factor;
        if result < 1.0 {
            return result;
        }
    }
}

/// `boost::random::discrete_distribution<int, double>`: Walker's alias table over the bins of the weights.
#[derive(Clone, Debug, PartialEq)]
pub struct DiscreteDistribution {
    /// `_impl._alias_table`: for each bin, the probability of keeping it and its alias.
    table: Vec<(f64, i32)>,
}

impl DiscreteDistribution {
    /// `discrete_distribution(first, last)`: `init(first, last)` (forward iterators; `init_empty` when there
    /// are no weights).
    pub fn new(weights: &[f64]) -> DiscreteDistribution {
        if weights.is_empty() {
            // init_empty
            return DiscreteDistribution { table: vec![(1.0, 0)] };
        }
        let input_size = weights.len();
        let mut below_average: Vec<(f64, i32)> = Vec::with_capacity(input_size);
        let mut above_average: Vec<(f64, i32)> = Vec::with_capacity(input_size);

        // real_alias_table::init_average: std::accumulate from 0 in order, divided by the size
        let mut weight_sum = 0.0f64;
        for &w in weights {
            weight_sum += w;
        }
        let mut table: Vec<(f64, i32)> = vec![(0.0, 0); input_size];
        let weight_average = weight_sum / input_size as f64;
        let normalized_average = 1.0f64; // get_weight(0)
        for (i, &w) in weights.iter().enumerate() {
            let val = w / weight_average; // normalize
            let elem = (val, i as i32);
            if val < normalized_average {
                below_average.push(elem);
            } else {
                above_average.push(elem);
            }
        }

        let b_end = below_average.len();
        let a_end = above_average.len();
        let (mut b, mut a) = (0usize, 0usize);
        while b != b_end && a != a_end {
            table[below_average[b].1 as usize] = (below_average[b].0, above_average[a].1);
            above_average[a].0 -= 1.0 - below_average[b].0; // get_weight(..) - b_iter->first
            if above_average[a].0 < normalized_average {
                below_average[b] = above_average[a];
                a += 1;
            } else {
                b += 1;
            }
        }
        for e in &below_average[b..b_end] {
            table[e.1 as usize].0 = 1.0;
        }
        for e in &above_average[a..a_end] {
            table[e.1 as usize].0 = 1.0;
        }
        DiscreteDistribution { table }
    }

    /// The alias table: for each bin, (the probability of keeping it, its alias).
    pub fn table(&self) -> &[(f64, i32)] {
        &self.table
    }

    /// `operator()(urng)`: a bin by `uniform_int(0, size - 1)`, then `test = uniform_01`; the bin if `test`
    /// is below its probability, else its alias (`accept` is always true for real weights).
    #[inline]
    pub fn sample<E: Engine32 + ?Sized>(&self, eng: &mut E) -> i32 {
        let result = uniform_int(eng, 0, (self.table.len() - 1) as i32);
        let test = uniform_01(eng);
        let e = self.table[result as usize];
        if test < e.0 {
            result
        } else {
            e.1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Seq(Vec<u32>, usize);
    impl Engine32 for Seq {
        fn next_u32(&mut self) -> u32 {
            let v = self.0[self.1];
            self.1 += 1;
            v
        }
    }

    #[test]
    fn signed_helpers() {
        assert_eq!(subtract_signed(i32::MAX, i32::MIN), u32::MAX);
        assert_eq!(subtract_signed(5, -5), 10);
        assert_eq!(subtract_signed(-1, -5), 4);
        assert_eq!(add_signed(u32::MAX, i32::MIN), i32::MAX);
        assert_eq!(add_signed(3, -5), -2);
        assert_eq!(add_signed(10, -5), 5);
    }

    #[test]
    fn buckets_and_rejection() {
        // range 2 (0..=2): bucket = (2^32-1)/3 = 1431655765, remainder 0 != 2
        let mut e = Seq(vec![u32::MAX, 1431655765 * 3, 1431655764], 0);
        assert_eq!(uniform_int(&mut e, 0, 2), 0);
        assert_eq!(e.1, 3); // two rejections
        // empty range: no engine call
        let mut e = Seq(vec![], 0);
        assert_eq!(uniform_int(&mut e, 7, 7), 7);
        let mut e = Seq(vec![0x80000000], 0);
        assert_eq!(uniform_01(&mut e), 0.5);
    }

    #[test]
    fn empty_and_single() {
        assert_eq!(DiscreteDistribution::new(&[]).table(), &[(1.0, 0)]);
        assert_eq!(DiscreteDistribution::new(&[3.0]).table(), &[(1.0, 0)]);
    }
}
