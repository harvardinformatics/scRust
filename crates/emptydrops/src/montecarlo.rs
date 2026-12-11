//! R3 (docs/PLAN.md E1 step 5): the Monte Carlo p-values, `.permute_counter` and its C++ `montecarlo_pval`
//! (DropletUtils 1.30.0, R/emptyDrops.R and src/montecarlo_pval.cpp), with `alpha = Inf` and one worker.
//!
//! - `o <- order(totals, probs)` over the tested droplets, `probs` being `obs.P`; `rle(totals[o])`;
//! - `.setup_pcg_state(10000)`: `generateSeedVectors(10000, nwords = 2)` from R's stream (the only draws
//!   from it in `emptyDrops`: 60,000 uniforms), streams 1 to 10,000;
//! - each iteration: `pcg32(convert_seed(seed_i), i)`, Boost's alias table over the ambient proportions,
//!   one molecule at a time up to each run's total, `curp += logprob[chosen]` then
//!   `curp -= std::log(++count[chosen])`, and at each run's total `std::lower_bound` over the run's sorted
//!   `obs.P` (the first value not below `curp`), whose position is counted;
//! - the counts accumulated within each run, then put back in the original order.
//!
//! Each iteration depends only on its own seed and stream, and the counts are integers, so the iterations
//! can be split across threads in any way with the same result (E2). The alias table depends only on the
//! proportions, so it is built once rather than in every iteration: building it draws nothing.

use rcompat::boost::DiscreteDistribution;
use rcompat::dqrng::generate_seed_vectors;
use rcompat::libm::log;
use rcompat::order::order_int_f64;
use rcompat::pcg::Pcg32;
use rcompat::rle::rle_int;
use rcompat::rng::RRng;

/// What `.permute_counter` hands `montecarlo_pval`, and what it gets back.
#[derive(Debug, Clone, PartialEq)]
pub struct Permuted {
    /// `o`: `order(totals, probs)` over the tested droplets (0-based).
    pub order: Vec<usize>,
    /// `rle(totals[o])`: the runs' totals and lengths.
    pub run_values: Vec<i32>,
    pub run_lengths: Vec<i32>,
    /// `probs[o]`.
    pub prob_sorted: Vec<f64>,
    /// `n.above` for each tested droplet, in their original order.
    pub n_above: Vec<i32>,
}

/// `order(totals, probs)`, `rle(totals[o])` and `probs[o]`.
pub fn setup(totals: &[i32], probs: &[f64]) -> (Vec<usize>, Vec<i32>, Vec<i32>, Vec<f64>) {
    let order = order_int_f64(totals, probs);
    let sorted: Vec<i32> = order.iter().map(|&i| totals[i]).collect();
    let (run_lengths, run_values) = rle_int(&sorted);
    let prob_sorted = order.iter().map(|&i| probs[i]).collect();
    (order, run_values, run_lengths, prob_sorted)
}

/// `.setup_pcg_state(niters)` with one worker: `generateSeedVectors(niters, nwords = 2)` from R's stream.
/// Iteration `i` (1-based) gets seed `i` and stream `i`.
pub fn seeds(rng: &mut RRng, niters: usize) -> Vec<[i32; 2]> {
    generate_seed_vectors(rng, niters, 2).into_iter().map(|s| [s[0], s[1]]).collect()
}

/// `montecarlo_pval(totalval, totallen, prob, ambient, iterations, alpha = Inf, seeds, streams)` over every
/// iteration, split into `threads` contiguous blocks: the counts per position of `prob`, accumulated within
/// each run (the vector `montecarlo_pval` returns).
pub fn montecarlo_pval(run_values: &[i32], run_lengths: &[i32], prob: &[f64], ambient: &[f64], seeds: &[[i32; 2]], threads: usize) -> Vec<i32> {
    let nvalues: usize = run_lengths.iter().map(|&l| l as usize).sum();
    assert_eq!(nvalues, prob.len(), "sum of run lengths does not equal length of 'P' vector");
    assert_eq!(run_values.len(), run_lengths.len(), "length of run value/length vectors are not the same");
    let mut above = vec![0i32; nvalues];
    if ambient.is_empty() || seeds.is_empty() {
        return above;
    }
    // logprob: std::log of each proportion, once
    let logprob: Vec<f64> = ambient.iter().map(|&a| log(a)).collect();
    let sampler = DiscreteDistribution::new(ambient);
    // std::log(++curnum) for every count a gene can reach: the same glibc log of the same integers, once
    let max_total = run_values.iter().copied().max().unwrap_or(0).max(0) as usize;
    let log_count: Vec<f64> = (0..=max_total).map(|k| log(k as f64)).collect();

    let threads = threads.clamp(1, seeds.len());
    let per = seeds.len().div_ceil(threads);
    let blocks: Vec<Vec<i32>> = std::thread::scope(|s| {
        let handles: Vec<_> = seeds
            .chunks(per)
            .enumerate()
            .map(|(b, chunk)| {
                let (logprob, sampler, log_count) = (&logprob, &sampler, &log_count);
                s.spawn(move || {
                    let first = b * per;
                    let mut counts = vec![0i32; nvalues];
                    let mut tracker = vec![0usize; ambient.len()];
                    for (k, seed) in chunk.iter().enumerate() {
                        let stream = (first + k + 1) as i32;
                        let mut generator = Pcg32::from_r(seed, stream).expect("generateSeedVectors' words always convert");
                        iteration(&mut generator, sampler, logprob, log_count, &mut tracker, run_values, run_lengths, prob, &mut counts);
                    }
                    counts
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().expect("a Monte Carlo thread panicked")).collect()
    });
    for counts in blocks {
        for (a, c) in above.iter_mut().zip(counts) {
            *a += c;
        }
    }
    // the number of simulations above each value: a running sum within each run
    let mut at = 0usize;
    for &len in run_lengths {
        for i in 1..len as usize {
            above[at + i] += above[at + i - 1];
        }
        at += len as usize;
    }
    above
}

/// One iteration of `montecarlo_pval`'s loop (`use_alpha` false).
#[allow(clippy::too_many_arguments)]
#[inline]
fn iteration(generator: &mut Pcg32, sampler: &DiscreteDistribution, logprob: &[f64], log_count: &[f64], tracker: &mut [usize], run_values: &[i32], run_lengths: &[i32], prob: &[f64], above: &mut [i32]) {
    tracker.fill(0);
    let mut curtotal: i32 = 0;
    let mut curp: f64 = 0.0;
    let mut at = 0usize;
    for (&curval, &curlen) in run_values.iter().zip(run_lengths) {
        let curlen = curlen as usize;
        while curtotal < curval {
            let chosen = sampler.sample(generator) as usize;
            curp += logprob[chosen];
            tracker[chosen] += 1;
            curp -= log_count[tracker[chosen]];
            curtotal += 1;
        }
        // std::lower_bound(pIt, pIt + curlen, curp): the first value not below curp
        let run = &prob[at..at + curlen];
        let higher = run.partition_point(|&p| p < curp);
        if higher < curlen {
            above[at + higher] += 1;
        }
        at += curlen;
    }
}

/// `.permute_counter(totals, probs, ambient, iter)` with one worker: the seeds from `rng` (which this
/// advances as R's stream is), then `montecarlo_pval`, and `n.above[o] <- n.above`.
pub fn permute_counter(totals: &[i32], probs: &[f64], ambient: &[f64], niters: usize, rng: &mut RRng, threads: usize) -> Permuted {
    let (order, run_values, run_lengths, prob_sorted) = setup(totals, probs);
    let seeds = seeds(rng, niters);
    let out = montecarlo_pval(&run_values, &run_lengths, &prob_sorted, ambient, &seeds, threads);
    let mut n_above = vec![0i32; out.len()];
    for (k, &i) in order.iter().enumerate() {
        n_above[i] = out[k];
    }
    Permuted { order, run_values, run_lengths, prob_sorted, n_above }
}

/// `PValue`: `(n.above + 1)/(niters + 1)`.
pub fn pvalues(n_above: &[i32], niters: usize) -> Vec<f64> {
    n_above.iter().map(|&n| (n as f64 + 1.0) / (niters as f64 + 1.0)).collect()
}

/// `Limited`: `n.above == 0`.
pub fn limited(n_above: &[i32]) -> Vec<bool> {
    n_above.iter().map(|&n| n == 0).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn independent_of_threads() {
        let ambient = [0.5, 0.25, 0.125, 0.0625, 0.0625];
        let totals = [3, 5, 5, 8, 2, 5];
        let probs = [-2.0, -4.0, -6.5, -9.0, -1.0, -3.0];
        let mut rng = RRng::new(12345);
        let one = permute_counter(&totals, &probs, &ambient, 200, &mut rng, 1);
        let mut rng7 = RRng::new(12345);
        let many = permute_counter(&totals, &probs, &ambient, 200, &mut rng7, 7);
        assert_eq!(one, many);
        assert_eq!(rng.random_seed(), rng7.random_seed());
        assert_eq!(one.run_values, vec![2, 3, 5, 8]);
        assert_eq!(one.run_lengths, vec![1, 1, 3, 1]);
        // within the run of 5s the counts accumulate: a lower obs.P has at least as many above it
        assert!(one.n_above[2] <= one.n_above[1] && one.n_above[1] <= one.n_above[5]);
    }
}
