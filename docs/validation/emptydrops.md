# emptyDrops (Step 4)

Validation of the emptyDrops port (docs/PLAN.md Part E), milestone by milestone. Recipes: [`validation/R/README.md`](../../validation/R/README.md) and [`validation/slurm/README.md`](../../validation/slurm/README.md); every file is listed in [`validation/manifest.toml`](../../validation/manifest.toml) (`milestone = "M27"`); the measurements are in [`validation/tolerances.toml`](../../validation/tolerances.toml) (`[emptydrops.*]`).

## M27: reference data

M27 builds the R reference data the port (M28–M32) is checked against (PLAN E4, E6). It ports nothing to Rust, so `cargo test` was not rerun. The new R runs were approved by the user on 2026-12-10. One row per run: [`emptydrops_m27.tsv`](emptydrops_m27.tsv).

### Outcome

| E6 criterion | Result |
|---|---|
| Sources | Fetched while planning: DropletUtils 1.30.0, dqrng 0.3.2, edgeR 4.8.2, beachmat 2.26.0, BH 1.90.0-1. |
| P1: the installed functions are the tarballs' | **Yes, 514 of 514** R functions of DropletUtils, edgeR, dqrng, beachmat and scuttle (formals and body). The installed dqrng and BH headers are byte-identical to the tarballs'. |
| `colBlockApply`'s blocks and `nzwhich`'s order | **One block** on every object (a `dgCMatrix` of all tested droplets, up to 93,711 columns and 132 M entries), entries in column-major order with rows increasing within each column. So each column's sum runs over its entries in stored order. |
| `emptyDrops` prints nothing and draws exactly 60,000 uniforms | **Yes, on all 21 runs**: no output, message or warning. `.Random.seed` after the call equals `set.seed(12345); runif(60000)`. |
| The panel table | [`validation/emptydrops_panel.tsv`](../../validation/emptydrops_panel.tsv): the rerun's 30 jobs (2026-12-03), all completed on the first attempt, with dimensions, cells, nodes, CPU type, time and peak RSS. |
| `export_emptydrops.R` for T, P and the 30 | **Yes**: tier T's test reference and the 30 saved objects (tier P among them), production profile. |
| Direct runs on T and P in both profiles, instrumented runs in one | **Yes**: 7 objects × 2 profiles direct (with the chain), 7 instrumented (portable): 21 runs, all complete. |
| Every direct run reproduces its saved cells and counts | **Yes, 14 of 14**: `cells/` equals the saved `_filtered_matrix/` (barcodes, `matrix.mtx`, `features.tsv`, decompressed) byte for byte. |
| The harness reproduces R's `n.above` on T and P | **Yes, 7 of 7**, every tested barcode, all 10,000 iterations ([below](#the-monte-carlo-harness)). |
| emptyDrops' files are the same under both kernels | **Yes, 7 of 7** (13 files each: the table, the ambient proportions, the cells at both cuts, the stream, `cells/`, and the object's `data` layer and metadata before the chain). |
| R's memory and time | **Measured** ([below](#memory-and-time)). |
| Fixtures in the manifest | **Yes**: every run, export, harness output and build, probe, comparison and log. |

The instrumented runs change nothing: their emptyDrops files equal the direct runs' in all 14 pairs. Each also checks its own dumps against the call's result: `LogProb = obs.P + rest.P`, `PValue = (n.above + 1)/10001`, `FDR = p.adjust(p, "BH")` with `p = 0` at `Total >= retain`, and the ambient vector equals the metadata's. All four checks hold on all seven.

### What was run

**The call** ([`lib/emptydrops.R`](../../validation/R/lib/emptydrops.R)) is the workflow's `emptydrops.R` at the pipeline's checkout (`eafeafe`, unchanged since `9dbbf1e`), read-only:
- its libraries;
- `read10xCounts(raw)` with the barcodes and `make.unique(Symbol)` as names;
- `set.seed(12345)`, then `emptyDrops(counts(...))` with every default;
- `FDR < 0.001`;
- the 10x directory it writes, verbatim;
- then `logNormCounts`, `as.Seurat(counts = "counts", data = "logcounts")`, `$Sample`, `RenameAssays(originalexp = "RNA")`, `percent.mt` by the pattern (no sample has an `mt_genes` list), and the chain (C1).

It ran in the production R env (R 4.5.3, DropletUtils 1.30.0, edgeR 4.8.2, dqrng 0.3.2, BH 1.90.0-1, beachmat 2.26.0, scuttle 1.20.0) on `sapphire` nodes, one CPU, in both profiles (A5b). Each job checked the kernel before running.

**The instrumented runs** put recording wrappers in DropletUtils' namespace around `.intColSums`, `.get_putative_empty`, `.compute_ambient_stats`, `.compute_multinom_prob_data`, `.compute_multinom_prob_rest`, `.permute_counter`, `.setup_pcg_state`, `montecarlo_pval` and `.interpolate_on_curve`. The call itself runs unchanged. Every stage of E1 goes to `stages/`:
- the totals, the dropped genes, the empty droplets and the ambient profile;
- Good–Turing's internals and proportions, before and after `.safe_good_turing`;
- the blocks, `obs.P` and `rest.P`;
- the order, the runs, the sorted `obs.P` (written "`LogProb`" here at first; M28 corrected it: `.permute_counter` sorts and compares `obs.P`), the seeds, the streams, `.Random.seed` after the seeds, and `montecarlo_pval`'s counts and `n.above`;
- the knee's curve, its window ends and midpoints;
- the p-values handed to BH.

**The objects:**

| object | tier | barcodes | tested | limited | retained | cells | at FDR < 0.01 | knee |
|---|---|---|---|---|---|---|---|---|
| test | T | 20,000 | 277 | 234 | 197 | 267 | 268 | 423.59499293961039 |
| SRR18256555 | P | 318,803 | 19,386 | 3,599 | 792 | 3,880 | 4,416 | 2799.9287467763579 |
| sc109 | P | 2,247,864 | 93,711 | 8,838 | 1,122 | 1,122 | 9,558 | 40664.573890285865 |
| 10xmousebrain | P | 1,872,742 | 51,599 | 12,187 | 7,398 | 12,289 | 12,797 | 7920.3996690621652 |
| sscovelli | P | 2,222,933 | 79,989 | 79,057 | 1,346 | 79,409 | 79,611 | 24554.941413189845 |
| amellifera | P | 3,345,311 | 93,357 | 69,410 | 773 | 72,702 | 76,744 | 42237.018600331008 |
| ghirsutum2 | P | 3,130,002 | 59,854 | 6,895 | 427 | 6,895 | 8,121 | 30589.241085815673 |

The numbers are identical in both profiles and in the instrumented runs. Every call equals the saved output's cell count. On sc109 every called cell is above the knee: the Monte Carlo calls no cell there at the default cut. On sscovelli and amellifera most tested droplets are `Limited` (`n.above = 0`, the smallest p-value 10,000 iterations can give).

### The Monte Carlo harness

[`validation/emptydrops_harness/`](../../validation/emptydrops_harness/) runs DropletUtils' `montecarlo_pval`, statement for statement, on R's own dumped inputs. Only the Rcpp vectors are replaced by `std::vector`:
- the inputs are the runs, the sorted `obs.P`, the ambient proportions, and the seeds and streams;
- the RNG is dqrng 0.3.2's `pcg32` and `convert_seed`;
- the sampler is BH 1.90's `discrete_distribution`;
- it is built with the R env's compiler (conda-forge GCC 16.2.0) and Makeconf's flags (`-O2 -march=nocona -mtune=haswell`, C++17), as `R CMD INSTALL` builds the package.

A second pass on a counting engine dumps, per iteration, the engine calls and draws, and full traces of iterations 1, 2, 5,000 and 10,000: each engine output, each chosen gene, `curp` and `lower_bound`'s position at each run. The alias table is dumped once.

| object | runs | tested | genes | result |
|---|---|---|---|---|
| test | 245 | 277 | 1,104 | identical |
| SRR18256555 | 2,519 | 19,386 | 20,703 | identical |
| sc109 | 5,966 | 93,711 | 31,974 | identical |
| 10xmousebrain | 10,001 | 51,599 | 25,156 | identical |
| sscovelli | 10,909 | 79,989 | 22,800 | identical |
| amellifera | 16,507 | 93,357 | 12,017 | identical |
| ghirsutum2 | 5,309 | 59,854 | 63,536 | identical |

On tier T, 27,210,000 draws took 54,420,006 engine calls: two per draw (`uniform_int`, then `uniform_01`), plus 6 rejections.

**A correction to Part E (E1 step 5).** The walk adds each molecule to `curp` in two steps, `curp += logprob[chosen]` and then `curp -= std::log(++count)`. `logprob` is `std::log` of each proportion, computed once before the iterations. That is two roundings per molecule, not the single `log(p) − log(n)` the planning text said. PLAN E1 now says so.

### The saved outputs

**Cells and counts.** Every direct run's `cells/` equals the saved `<sample>_emptydrops_filtered_matrix/` byte for byte after decompression: barcodes, the `writeMM` matrix, and the three-column features. That holds for 14 of 14 runs, tier T's test reference included. While planning, PLAN E1 and E7 said the test reference's `features.tsv` predated `9dbbf1e`. In fact `9dbbf1e` refreshed it too, so it lists the gene IDs in column 1. PLAN now says so.

**The objects.** The exports of the 30 saved objects and tier T's test reference hold their RNA counts, the chain's labels, and option A's parts: the RNA `data` layer and every metadata column (`nCount_originalexp`, `nFeature_originalexp`, `Sample`, `Barcode`, `sizeFactor`, `nCount_RNA`, `nFeature_RNA`, `percent.mt`, and the chain's columns).
- **Production profile:** every direct run, chain included, reproduces its saved object on all 7: every metadata column (the silhouette widths and purities too), the `data` layer, and the levels and cluster ids, identical.
- **Portable profile:** the clusters are identical; the silhouette widths (7 objects) and the neighbourhood purities (2) differ in the last bits. That is Part C's floor; emptyDrops' own files do not differ.

**For M31 (option A).** The saved `data` layer is scuttle's `logcounts`, and R's `log2(x/sf + 1)` on the stored values does not give it bit for bit (the export records `data_is_log2_counts_over_sf: false` on tier T). The port must follow scuttle's `normalizeCounts`, as M20 already does for scDblFinder.

### Memory and time

R's own call and the whole direct run, against the workflow's job (sacct, the rerun of 2026-12-03). The direct runs write the chain's results at level `full`, which the workflow does not, so their totals exceed the job's.

| object | `emptyDrops` call (s) | direct run (s, production) | peak RSS (GiB, production) | workflow job | workflow peak (GiB) |
|---|---|---|---|---|---|
| test | 1.4 | 18.5 | 1.06 | | |
| SRR18256555 | 18.7 | 108 | 3.6 | 00:01:40 | 2.6 |
| sc109 | 139 | 293 | 5.4 | 00:03:54 | 4.5 |
| 10xmousebrain | 66.5 | 1,004 | 14.0 | 00:05:44 | 10.2 |
| sscovelli | 209 | 1,691 | 62.9 | 00:19:15 | 56.2 |
| amellifera | 166 | 2,782 | 39.3 | 00:17:55 | 34.3 |
| ghirsutum2 | 163 | 560 | 16.6 | 00:06:37 | 14.6 |

Without the chain, the instrumented runs peak at 0.9–15.5 GiB. Amellifera, with the most entries, is the highest.

## M28: rcompat's primitives (R0)

M28 adds to `rcompat` the primitives the port needs beyond Steps 1–3 (PLAN E3, E5). Each one is translated statement for statement from the code R's run executes, and checked bit for bit, with each engine's call count, against vectors from that code. No BLAS is involved, so the criterion is exact on any machine (`[emptydrops.R0]`). The user's go-ahead for M28 was given on 2026-12-10.

| Module | What it ports | Source |
|---|---|---|
| `dqrng` | `generateSeedVectors`, `R_random_u32`, `R_random_int`; `convert_seed<uint64_t>` for `int` words | dqrng 0.3.2 |
| `pcg` | `pcg32` (`setseq_xsh_rr_64_32`: the constructor with a stream, `bump`, the output of the state before each step, XSH RR) | dqrng 0.3.2's `pcg_random.hpp` |
| `boost` | `uniform_int_distribution<int>` (`generate_uniform_int` with `add` and `subtract`), `uniform_01<double>`, `discrete_distribution`'s alias table and draw | BH 1.90.0-1 |
| `padjust` | `p.adjust(p, "BH")`, with `cummin` and `n` counted after the NAs are dropped | R 4.5.3 |
| `findinterval` | `findInterval` (`findInterval2`, `ilo` carried between `x`'s) | R 4.5.3 |
| `rle` | `rle` of integers and doubles | R 4.5.3 |
| `order::order_int_f64` | `order(a, b)` by an integer and a double key (radix: stable, `-0 == 0`, NA last) | R 4.5.3 |

### Vectors

Both generators read no `.rds` and use no BLAS; each took seconds on a login node. The fixtures are in `tests/fixtures/rcompat/` (1.27 MB) and the test is [`crates/rcompat/tests/r0_vectors.rs`](../../crates/rcompat/tests/r0_vectors.rs).

- **R** ([`validation/R/r0_vectors.R`](../../validation/R/r0_vectors.R); R 4.5.3, dqrng 0.3.2):
  - `generateSeedVectors` after `set.seed`, 8 cases. Among them is the workflow's `set.seed(12345)` with 10,000 seeds of 2 words. Each case also has `.Random.seed` after the call and the next three uniforms.
  - `p.adjust(.., "BH")`, 16 cases: ties, NA and NaN, all NA, zeros, values above 1, `Inf`, negative values, tiny values, and an emptyDrops-like case of `(n.above + 1)/10001` with zeros and NA.
  - `findInterval`, 100 cases: six vectors under all 16 settings of `rightmost.closed`, `all.inside`, `left.open` and `checkNA`, with `x` in random order; an unsorted `vec` without the check; the check's errors.
  - `rle`, 10 cases: integers and doubles, with NA, NaN and `-0`.
  - `order(a, b)`, 5 cases: ties, NA and NaN in either key.
- **C++** ([`validation/cxx/r0_boost_vectors.sh`](../../validation/cxx/r0_boost_vectors.sh)): built as `R CMD INSTALL` built DropletUtils, against the installed dqrng and BH headers (checked identical to the tarballs), with the R env's GCC 16.2.0 and Makeconf's flags.
  - `convert_seed`, 13 cases, including its out-of-range errors.
  - `pcg32`: 1,000 outputs for each of 10 seed and stream pairs, including negative streams (sign-extended) and empty, one- and two-word seeds.
  - `uniform_int`: 1,000 draws for each of 21 ranges. The ranges include the gene counts of tiers T and P (1,104 to 63,536), the empty range, the engine's own range, and ranges where half the outputs are rejected.
  - `uniform_01`, 1,000 draws for each of the 10 engines.
  - The alias table for 15 weight vectors: empty, one weight, equal weights, `1/7`s, tiny, zeros, all zero, a sum that overflows, random ones, a Good–Turing-like profile and one dominant weight. Each table is followed by 2,000 draws.

All 10 suites hold, bit for bit and engine call for engine call.

### On R's own runs

[`crates/rcompat/tests/r0_emptydrops.rs`](../../crates/rcompat/tests/r0_emptydrops.rs) checks the same functions on M27's seven instrumented runs and harness outputs (`data/emptydrops/<object>/runs/instrumented-portable-c1/`; skipped without `data/`, as in CI):
- `set.seed(12345)` then `generateSeedVectors(10000, 2)` gives R's seeds (`r3_seeds`) and R's `.Random.seed` after them; the streams are 1 to 10,000;
- `discrete_distribution` over R's ambient proportions gives the harness's alias table;
- `std::log` (glibc) of the proportions gives the harness's `logprob`;
- in iterations 1, 2, 5,000 and 10,000, `pcg32` from R's seed and stream gives the harness's engine outputs, and the sampler its chosen genes, with the iteration's engine calls and draws;
- `order(totals, obs.P)` over the tested barcodes gives R's order; `rle` of the sorted totals gives R's runs; `obs.P[o]` gives `montecarlo_pval`'s `prob`.

| object | genes | tested | runs | result |
|---|---|---|---|---|
| test | 1,104 | 277 | 245 | identical |
| SRR18256555 | 20,703 | 19,386 | 2,519 | identical |
| sc109 | 31,974 | 93,711 | 5,966 | identical |
| 10xmousebrain | 25,156 | 51,599 | 10,001 | identical |
| sscovelli | 22,800 | 79,989 | 10,909 | identical |
| amellifera | 12,017 | 93,357 | 16,507 | identical |
| ghirsutum2 | 63,536 | 59,854 | 5,309 | identical |

### Findings

- **The Monte Carlo compares `obs.P`, not `LogProb`.** `.permute_counter` is called with `probs = obs.P`, the data part of the log-probability. `montecarlo_pval`'s `curp` likewise leaves out the multinomial coefficient. Within a run of equal totals `rest.P` is constant, so the order is the same either way, but the values compared are `obs.P`'s. PLAN E1, E4 and E7 and M27's text above said `LogProb`; they now say `obs.P`. M27's harness was given the right values (`r3_prob_sorted` is `obs.P[o]`), so its results stand.
- **`findInterval`'s `checkNA` has no effect in R 4.5.3.** `do_findinterval` tests `if (chkNA)` on the argument's SEXP, a pointer that is never NULL, not on its value. So an NA or NaN `x` gives NA even with `checkNA = FALSE`, which is how `.interpolate_on_curve` calls it. The vectors show this, and the port does the same.
- **`rcompat` had only one-key `order`.** PLAN E3 listed `order` with several keys as already there. M28 adds `order(integer, double)` for `order(totals, probs)`.
- **On a 32-bit engine, Boost's samplers reach few branches.** `uniform_01` never redraws: the output times 2^-32 is always below 1. `uniform_int` uses only three branches: an empty range, the engine's own range, and the bucketing loop. Over the panel's gene counts that loop rejects rarely (6 times in tier T's 27.2 million draws, M27). The vectors force rejections with wide ranges.

### Tests

`cargo test --workspace` in debug and release (`validation/slurm/m28_cargo_tests.sbatch`, the portable profile): job 1183121 on an Intel Xeon Platinum 8268 node, kernel Haswell. Both profiles: 367 passed, 0 failed, 3 ignored (the same 3 as before M28, run on compute nodes), 62 suites, no warnings. `r0_vectors` (10 tests) and `r0_emptydrops` (the 7 objects) are among them. Records: `data/emptydrops/m28/cargo_tests/1183121/` in the manifest (`milestone = "M28"`, [`validation/python/m28_manifest.py`](../../validation/python/m28_manifest.py)).

## M29: the deterministic stages (R1, R2, R4, R5)

M29 ports every stage of the call that uses no random numbers, into a new library crate, `crates/emptydrops`. Each piece is translated statement by statement from the R and C code the call runs (PLAN E1, steps 1–4 and 6–8). It is checked bit for bit against M27's instrumented runs of R, on tier T and the six tier-P samples. No BLAS is involved, so the criteria are exact on any machine (`[emptydrops.R1]`, `R2`, `R4`, `R5`). The Monte Carlo (R3) is M30. The user's go-ahead for M29 was given on 2026-12-10.

| Module | Stage | What it ports | Source |
|---|---|---|---|
| `ambient` | R1 | `round(m)`, `.intColSums`, `.get_putative_empty`, `.compute_ambient_stats`, `.safe_good_turing` | DropletUtils 1.30.0 |
| `goodturing` | R1 | `goodTuring` (the C `good_turing`), `goodTuringProportions` | edgeR 4.8.2 |
| `logprob` | R2 | `.compute_multinom_prob_data` and `.compute_multinom_prob_rest` with `alpha = Inf`; `LogProb` | DropletUtils 1.30.0 |
| `knee` | R4 | `barcodeRanks`' knee and inflection (`.barcode_ranks`, `.interpolate_on_curve`) | DropletUtils 1.30.0 |
| `calls` | R5 | `retain`, the p-values given to `p.adjust` (0 at or above `retain`), `FDR`, the workflow's cells | DropletUtils 1.30.0, `emptydrops.R` |
| `rcompat::summary::cumsum` | R4 | `cumsum` for doubles, in long double, with `handleNaN` | R 4.5.3 |

### What decides exactness

- **Good–Turing in C.** edgeR's `good_turing` mixes `int` and `double` arithmetic and calls glibc's `log` and `exp`. The port keeps each conversion where C makes it: `bigN += Obs[i] * Freq[i]` is an `int` product, and `log(2*Freq[i])` the log of an `int`. The installed `edgeR.so` was built with `-march=nocona -O2`, and its `good_turing` has no fused multiply-add (checked in the disassembly), so each operation rounds on its own, as in the port.
- **Long-double sums.** Each `obs.P` is `tapply(..., sum)` over a column's entries, R's `sum` in 80-bit long double, in `nzwhich`'s order (one column-major block, M27's probe). `barcodeRanks`' distances along the curve go through `cumsum`, which also accumulates in long double. `rcompat` had `sum` but not `cumsum`, so M29 adds it. A double accumulator would differ in the last bits.
- **R's functions, not Rust's.** `log10` is glibc's (R's `logbase` for base 10), `lfactorial(x)` is R's `lgammafn(x + 1)`, `10^y` is `R_pow`, and `x^2` is `x * x`.
- **`NA` logic in the knee.** Comparisons with NaN give `NA`, which `which()` drops; `which.min` skips NaN and keeps the first minimum. The port carries this logic, though no object reaches a NaN.

### On R's own runs

[`crates/emptydrops/tests/m29_stages.rs`](../../crates/emptydrops/tests/m29_stages.rs) reads each run's raw matrix in place (the path in its `summary.json`). It runs every stage from that matrix, checks it against the dumps (`stages/`), and, where R's input to a stage is dumped, also runs the stage on R's input:
- **R1:** the totals; the putative empty droplets; the discarded genes, and the kept genes' indices in `ambient.tsv`; the ambient profile; `goodTuring`'s `count`, `n`, `n0`, `P0` and `proportion`; `goodTuringProportions`; `.safe_good_turing`'s proportions, also on R's own input, and the proportions `ambient.tsv` holds.
- **R2:** the tested barcodes; `obs.P`, from our proportions and from R's; `rest.P`; `LogProb` for every barcode in `emptydrops.tsv.gz`.
- **R4:** `barcodeRanks`' curve (`x`, `y`, the stepwise and cumulative distances), both `.interpolate_on_curve` calls (targets and results), the knee, the inflection and `retain`.
- **R5:** given R's `PValue`, the p-values given to `p.adjust` (`r5_pvalue_for_bh`), `FDR` for every barcode, and the cells at FDR < 0.001 (the workflow's cut) and < 0.01 (the cut before `665b78d`), against `cells_fdr0.001.txt` and `cells_fdr0.01.txt`.

Tier T runs in the default `cargo test`. Tier P is an ignored test, run by [`validation/slurm/m29_stages.sbatch`](../../validation/slurm/m29_stages.sbatch): job 1286150, on an Intel Xeon Platinum 8268 node, release build. It took 2 min 41 s in all, with a peak RSS of 4.35 GiB. Both are skipped without `data/`, as in CI.

| object | barcodes | genes kept | tested | knee | cells (FDR < 0.001) | cells (< 0.01) | result |
|---|---|---|---|---|---|---|---|
| test | 20,000 | 1,104 of 2,000 | 277 | 423.59 | 267 | 268 | identical |
| SRR18256555 | 318,803 | 20,703 of 32,285 | 19,386 | 2,799.93 | 3,880 | 4,416 | identical |
| sc109 | 2,247,864 | 31,974 of 38,993 | 93,711 | 40,664.57 | 1,122 | 9,558 | identical |
| 10xmousebrain | 1,872,742 | 25,156 of 32,285 | 51,599 | 7,920.40 | 12,289 | 12,797 | identical |
| sscovelli | 2,222,933 | 22,800 of 28,754 | 79,989 | 24,554.94 | 79,409 | 79,611 | identical |
| amellifera | 3,345,311 | 12,017 of 12,398 | 93,357 | 42,237.02 | 72,702 | 76,744 | identical |
| ghirsutum2 | 3,130,002 | 63,536 of 99,452 | 59,854 | 30,589.24 | 6,895 | 8,121 | identical |

The cells at the workflow's cut are the panel's counts (`validation/emptydrops_panel.tsv`). On these matrices, reading the raw matrix took up to 22 s and the stages up to 31 s, in a release build. The timings are only indicative until M30's benchmark.

### Findings

- **No object reaches `.safe_good_turing`'s correction.** Every ambient profile has singletons, so `P0 > 0` and no proportion is 0 before the correction. The branch is ported and covered by a unit test, but R's runs do not exercise it.
- **`rcompat` lacked `cumsum`.** PLAN E3 listed what M29 reuses from `rcompat` without it. `cumsum` is now in `rcompat::summary`, with R's `handleNaN`.

### Tests

`cargo test --workspace` in debug and release (`validation/slurm/m29_cargo_tests.sbatch`, the portable profile): job 1286862 on an Intel Xeon Platinum 8268 node, kernel Haswell. Both profiles: 375 passed, 0 failed, 4 ignored (the 3 from before and tier P's `m29_tier_p`, run by job 1286150 above), 65 suites, no warnings. The 8 new tests are `emptydrops`' 6 unit tests, `m29_tier_t` and `rcompat`'s `cumsum_in_long_double`. The job's log records commit `4a149af` because it ran on the working tree before the commit. Records: `data/emptydrops/m29/` and the sbatch logs, in the manifest (`milestone = "M29"`, [`validation/python/m29_manifest.py`](../../validation/python/m29_manifest.py)).

## M30: the Monte Carlo, the command and the library entry point

M30 completes emptyDrops itself (PLAN E1 step 5, E3, E5). It ports the Monte Carlo p-values (R3) into `crates/emptydrops` and adds three things:
- the library entry point, `emptydrops::run::run` (A3): from the raw counts in memory to every output, with no file I/O;
- the command, `scrust emptydrops`;
- `scrust validate emptydrops`.

No BLAS is involved, so every criterion is exact on any machine (`[emptydrops.R3]`, `outputs`, `saved_outputs`, `in_memory`, `threads`). The user's go-ahead for M30 was given on 2026-12-11.

| Module | What it ports or does | Source |
|---|---|---|
| `montecarlo` | `.permute_counter` (`order(totals, probs)`, `rle`, `n.above[o] <- n.above`), `.setup_pcg_state` with one worker, and the C++ `montecarlo_pval` with `alpha = Inf`; `PValue` and `Limited` | DropletUtils 1.30.0 |
| `run` | `set.seed(seed)`, `emptyDrops(m)` with every default (`.test_empty_drops`' collation, `.empty_drops`' `retain` and BH), the cut, and the called cells' counts | DropletUtils 1.30.0, `emptydrops.R` |
| `output` | `emptydrops.tsv.gz`, `ambient.tsv` and `summary.json`'s result, in the R reference script's layout | `validation/R/lib/emptydrops.R` |

### What decides exactness

- **The engine calls.** Each iteration makes a fresh `pcg32` from R's seed and stream, and each molecule is one `discrete_distribution` draw: Boost's `uniform_int`, then `uniform_01`. These are M28's ports, already checked call for call against the harness.
- **Two roundings per molecule.** As `montecarlo_pval` does it: `curp += logprob[chosen]`, then `curp -= std::log(++count)`. Both logs are glibc's. The logs of the counts 1 to the largest total are computed once, as are the proportions' logs. They are the same values, so nothing changes.
- **One alias table.** R builds the sampler in every iteration from the same proportions. Building draws nothing, so the port builds it once.
- **`lower_bound`.** It finds the first sorted `obs.P` not below `curp` (`partition_point(p < curp)`). R's comparison is reproduced on R's values, not recomputed.
- **Threads.** The iterations are split into contiguous blocks, one per thread, each with its own counts. Every iteration uses only its own seed and stream, and the counts are integers, so the sums do not depend on the split.

### On R's own runs

[`crates/emptydrops/tests/m30_stages.rs`](../../crates/emptydrops/tests/m30_stages.rs) checks two things:
- **Teacher-forced (tier T, 1 and 3 threads):** `montecarlo_pval` on R's runs, sorted `obs.P` and proportions, with the seeds from `set.seed(12345)`, gives R's counts (`r3_mc_out`), and R's order turns them into R's `n.above`.
- **Chained (tier T at 1 and 4 threads; tier P at 8):** the whole call from each raw matrix, through `run`, gives:
  - R's order, runs and `n.above`;
  - `.Random.seed` after the seeds and after the call;
  - the p-values given to BH.

  Its files are identical to both direct runs' (`direct-portable-c1`, `direct-production-c1`):
  - `emptydrops.tsv.gz` (decompressed) and `ambient.tsv`, byte for byte;
  - the cells at 0.001 and 0.01;
  - `cells/`: barcodes, feature lines, every stored entry;
  - `summary.json`'s numbers, the metadata and the digests of the stream.

Tier P ran in job 1571899 on an Intel Xeon Platinum 8268 node, release build, 8 threads: 3 min 50 s in all, with a peak RSS of 5.6 GiB.

### The command

[`validation/slurm/m30_tiers.sbatch`](../../validation/slurm/m30_tiers.sbatch) (job 1571914, Xeon Platinum 8268, 8 CPUs) ran `scrust emptydrops` on each object at `--threads 8` and `--threads 1`. Then `scrust validate emptydrops` compared the 8-thread run with:
- both R direct runs;
- the workflow's saved `_filtered_matrix/` (the test reference's for tier T, the rerun of 2026-12-03 for tier P).

| object | vs R (portable) | vs R (production) | vs saved | 1 = 8 threads | cells | 8 threads (s) | peak RSS (GiB) | 1 thread (s) | R's `emptyDrops` call (s, M27) |
|---|---|---|---|---|---|---|---|---|---|
| test | identical | identical | identical | yes | 267 | 0.25 | 0.01 | 0.62 | 1.4 |
| SRR18256555 | identical | identical | identical | yes | 3,880 | 3.3 | 0.24 | 7.1 | 18.7 |
| sc109 | identical | identical | identical | yes | 1,122 | 21.7 | 1.41 | 68.1 | 139 |
| 10xmousebrain | identical | identical | identical | yes | 12,289 | 21.7 | 1.67 | 48.0 | 66.5 |
| sscovelli | identical | identical | identical | yes | 79,409 | 37.1 | 2.17 | 132.8 | 209 |
| amellifera | identical | identical | identical | yes | 72,702 | 57.1 | 4.28 | 140.2 | 166 |
| ghirsutum2 | identical | identical | identical | yes | 6,895 | 35.8 | 2.62 | 92.9 | 163 |

The command's times include reading the raw matrix and writing every file. R's are the `emptyDrops` call alone, from M27's table. The benchmark proper, against R's whole run and the workflow's job, is M32's (A7 step 6), so these numbers are indicative only.

[`crates/scrust/tests/m30.rs`](../../crates/scrust/tests/m30.rs) runs on committed fixtures, tier T's raw matrix and R's portable direct run (`tests/fixtures/emptydrops/test/`), so it also runs in CI:
- **Against R:** the command reproduces R's files, both cuts, `cells/` and the summary's numbers.
- **The validator** passes, and so does the manifest check.
- **In memory:** the library's result, written, gives the command's bytes.
- **Threads:** `--threads 1` and `5` give the same bytes.
- **Refusals:** an unknown option, an `--fdr` out of range, or a previous run in `--out` is refused.

### Findings

- **The Monte Carlo is not the bottleneck it is in R.** At one thread the command, reading and writing included, is faster than R's call alone on every object. At 8 threads it is 3–9 times faster.
- **R's first M27 run wrote `alpha = Inf` as JSON `null`.** That run is tier T's production run. JSON has no `Inf`, and that run predates the R script's switch to writing the string `"Inf"`; every later run says `"Inf"`. Its emptyDrops files are identical to the others', so this is how R recorded the value, not a difference. The validator and the stage test read that `null` as `Inf` and say so.
- **Two new manifest roles:** `droplet_table` (`emptydrops.tsv.gz`) and `ambient_profile` (`ambient.tsv`), with `cells/` under the existing raw-count roles. New roles are allowed within schema version 1 (docs/output_manifest.md). The loaders' role lists gain them in M31, which changes the loaders anyway.
- **Fixtures:** tier T's add about 0.5 MB to `tests/fixtures/`, which was already above its 20 MB budget (about 32 MB).

### Tests

`cargo test --workspace` in debug and release (`validation/slurm/m30_cargo_tests.sbatch`, the portable profile) ran as job 1572232 on an Intel Xeon Platinum 8268 node, kernel Haswell. In both profiles:
- **380 passed, 0 failed, 5 ignored, 67 suites, no warnings.** The 5 ignored are the 4 from before and tier P's `m30_tier_p`, which job 1571899 ran (above).
- **The 5 new tests:** `montecarlo`'s unit test, `m30_tier_t` and `crates/scrust/tests/m30.rs`' three.

The jobs ran on the working tree before the commit, so their logs record commit `cf7238c`. Records: `data/emptydrops/m30/`, the sbatch logs and the tier-T fixtures, in the manifest (`milestone = "M30"`, [`validation/python/m30_manifest.py`](../../validation/python/m30_manifest.py)).

## M31: the called cells' clustering and the saved object's own parts

M31 clusters the called cells in process, as the workflow's `emptydrops.R` does before saving (PLAN E3, E6). It also carries the saved object's own normalisation and metadata (option A of E3). The user's go-ahead was given on 2026-12-11. The same day the user chose where option A's parts go: in a new `scrust cluster` option, so that `cells_clusters/` stays exactly what `scrust cluster` writes.

| Piece | What it does |
|---|---|
| `scrust emptydrops --cluster` | After the call, the cells go from memory to the chain's entry point (C3h). `cells_clusters/` is what `scrust cluster --counts <out>/cells --preset workflow --percent-mt` writes, as a nested output. `percent.mt` is computed as the workflow's object holds it (the pattern, or `--mt-genes`), and the PCA guard names `emptydrops`' context. Options: `--cluster-preset`, `--cluster-params`, `--cluster-metadata`, `--mt-genes`. The re-clustering module of M15 and M24 is shared, under its own prefix and directory. |
| `--cluster-export` | The export, as `scrust cluster --export --log-norm-counts` writes it, with `cells_metadata.tsv` (written in the parent and given as `--metadata`): `nCount_originalexp`, `nFeature_originalexp`, `Sample` (with `--sample`) and `Barcode`. |
| `scrust cluster --log-norm-counts` | scuttle 1.20.0's `logNormCounts()` on the input counts, through M20's port (`librarySizeFactors`, centred to mean 1, then `log1p(x/sf)/log(2)` on the stored entries). `metadata.tsv` gains `sizeFactor`, before `--metadata`'s columns. With `--export`, `rna_logcounts.mtx.gz` holds the values: role `rna_logcounts`, scale `log_normalized_counts`, marked NOT raw counts. |
| The loaders | R: scuttle's logcounts go in the RNA assay's `data` layer (Seurat) and a `logcounts` assay (SingleCellExperiment, `sizeFactors()` from `colData`). Python: `layers["logcounts"]`. The new columns are typed as R holds them, with `Sample` and `Barcode` kept as text; in R they are put in the order of the workflow's object. The new roles and scale are in both packages' lists, and the slots refuse anything else. |
| The manifest | The roles `rna_logcounts` and `cell_annotations` and the scale `log_normalized_counts` (new values within version 1, docs/output_manifest.md). |
| Memory | At the hand-off the allocator is settled (`scio::memory::settle`, M15), as `scrust doubletfinder` does. |

### The checks

[`validation/slurm/m31_cluster.sbatch`](../../validation/slurm/m31_cluster.sbatch) ran on tier T and the six tier-P objects, in both profiles: jobs 1660534 (portable, Haswell) and 1660537 (production, SapphireRapids), on `sapphire` nodes with 8 threads.

| Check | Portable | Production |
|---|---|---|
| (a) in process against the two-command route (`scrust emptydrops`, then `scrust cluster --counts <out>/cells --preset workflow --percent-mt [--log-norm-counts --metadata <out>/cells_metadata.tsv --export]`): every file byte for byte, apart from the timings and the command line; every manifest checks | identical, 7 of 7 | identical, 7 of 7 |
| (r) the clustering against M27's direct R run of the same profile: labels, levels, silhouette widths, purities, the RNA and SCT columns | identical, 7 of 7 | identical, 7 of 7 |
| (r) option A against the same R run: `nCount_originalexp`, `nFeature_originalexp`, `Sample`, `Barcode`, `sizeFactor`, `percent.mt` and the RNA data layer | identical, 7 of 7 | identical, 7 of 7 |
| (b) option A against the saved object | identical, 7 of 7 | identical, 7 of 7 |
| (b) the clustering against the saved object (K12's checks), and on P the numbers the rerun's job logged | labels, levels, RNA and SCT columns identical; the scores differ in the last bits (below) | identical, 7 of 7 |

In the portable profile the saved objects' silhouette widths differ in the last bits on every object, and the neighbourhood purities on test (2 cells) and sscovelli (2 cells). R's own portable runs differ from the saved objects in the same way (M27): this is Part C's floor, and against R's portable run everything is identical.

| object | cells | clusters | peak in process (GiB) | the larger step's | with the export | the larger step's | in process with the export (s, portable) |
|---|---|---|---|---|---|---|---|
| test | 267 | 4 | 0.02 | 0.05 | 0.02 | 0.05 | 1 |
| SRR18256555 | 3,880 | 18 | 0.24 | 0.24 | 0.26 | 0.32 | 8 |
| sc109 | 1,122 | 10 | 1.41 | 1.41 | 1.41 | 1.41 | 25 |
| 10xmousebrain | 12,289 | 23 | 1.66 | 1.66 | 1.66 | 1.66 | 85 |
| sscovelli | 79,409 | 37 | 3.29 | 3.16 | 3.49 | 3.38 | 126 |
| amellifera | 72,702 | 42 | 4.44 | 4.29 | 4.50 | 4.35 | 196 |
| ghirsutum2 | 6,895 | 23 | 2.63 | 2.62 | 2.63 | 2.62 | 45 |

The table is the portable profile; production's peaks are within 0.01 GiB of these. "The larger step's" is the larger of the two commands' peaks in the two-command route. The in-process peak is the larger of the two steps', not their sum. On the two largest objects it is up to 0.15 GiB (4%) above the larger step's, set during SCTransform, against M24's 0.04 GiB. For comparison, the workflow's own jobs peaked at 56.2 GiB (sscovelli) and 34.3 GiB (amellifera).

### Loaders

[`validation/slurm/m14_tests.sbatch`](../../validation/slurm/m14_tests.sbatch) (job 1657859): R 101 tests, 0 failed; Python 16 passed. The new tests load `scrust emptydrops --cluster --cluster-export`'s output in three ways:
- **Seurat:** the RNA `data` layer equals scuttle's `logNormCounts()` run in the same R session on the same counts, bit for bit, and so does `sizeFactor`; the columns are typed and ordered as the workflow's object holds them, and the logcounts are refused for the RNA counts.
- **SingleCellExperiment:** the `logcounts` assay and `sizeFactors()`.
- **AnnData:** `layers["logcounts"]`, exactly as written, and `obs`' types.

### Findings

- **The in-process peak first rose up to 12% above the larger step's.** That was SRR18256555's 0.27 GiB against 0.24; glibc kept the call's freed pages resident, as M15 found. Settling the allocator at the hand-off brought it to the figures above, and both rounds' outputs are identical. The first round is kept in `data/emptydrops/m31/run1/`.
- **scuttle names `logcounts@x`.** Its division leaves the size factors' names (the barcodes) on the values, so `identical()` of the two matrices fails on that attribute alone. The loaders' first test run (job 1656296) compared the whole matrices and failed on it. The test now compares the values, entries and dimnames, which are identical; the RNA data layer in the saved object's export equals ours line for line.
- **Sample ids that look like numbers stay text.** Both loaders keep `Sample` and `Barcode` as text (tested with `--sample 007`).

### Tests

`cargo test --workspace` in debug and release (`validation/slurm/m31_cargo_tests.sbatch`, the portable profile) ran as job 1660637 on an Intel Xeon Platinum 8268 node, kernel Haswell. Both profiles: 382 passed, 0 failed, 5 ignored, 68 suites, no warnings.

The 2 new tests are in [`crates/scrust/tests/m31.rs`](../../crates/scrust/tests/m31.rs), on the committed tier-T fixtures:
- the two routes, byte for byte, with and without the export; the export's parts; the manifests;
- the refusals.

M24's re-clustering tests pass unchanged on the shared module. Records: `data/emptydrops/m31/`, the loaders' test outputs and the sbatch logs, in the manifest (`milestone = "M31"`, [`validation/python/m31_manifest.py`](../../validation/python/m31_manifest.py)).

## M32: the full panel, the benchmark and the guide

M32 runs `scrust emptydrops --cluster --cluster-export` on all 30 outputs of the workflow's rerun of 2026-12-03, adds emptyDrops' rows to the benchmark, and adds its page to the user guide (PLAN E4, E6; A7's steps 5–7). The user's go-ahead was given on 2026-12-12. With it, Step 4 is complete.

### The full panel

[`m32_panel.sbatch`](../../validation/slurm/m32_panel.sbatch) ran one array task per sample (jobs 1958302 and 1958381), from the raw matrix read in place. It ran in the production profile, on the CPU type every rerun job ran on (Sapphire Rapids, OpenBLAS's own kernel), with 8 threads and binary `scrust-7a78e77` (main at M31's merge). Each sample ran in two ways:
- in process (`inprocess/`: `--cluster --cluster-export --sample <sample>`);
- as the two commands (`two/`: `scrust emptydrops`, then `scrust cluster --counts run/cells --preset workflow --percent-mt --log-norm-counts --metadata run/cells_metadata.tsv --export`).

R is not re-run.

| Check | Samples | Result |
|---|---|---|
| `cells/` against the saved `<sample>_emptydrops_filtered_matrix/` (`scrust validate emptydrops --saved`): the called barcodes in order, every stored entry, the feature lines | 30 | **identical** (856,270,532 values) |
| (a) The in-process route against the two commands: every file byte for byte, the summaries' timings and command line aside | 30 | **identical** (1,170 files) |
| (b) The clustering against the saved objects (M27's exports, K12's checks): labels and levels, silhouette widths, purities, the RNA and SCT columns, and the numbers FindClusters logged in the job | 30 | **identical** (5,582,367 values) |
| Option A against the saved objects: `nCount_originalexp`, `nFeature_originalexp`, `Sample`, `Barcode`, `sizeFactor`, `percent.mt` and the RNA data layer (scuttle's logcounts) | 30 | **identical** (858,224,905 values) |
| Every manifest: the in-process run's, with its nested output, and the second command's output | 30 | **pass** |

The per-sample table is [`emptydrops_m32.tsv`](emptydrops_m32.tsv) ([`m32_summary.py`](../../validation/python/m32_summary.py)). In all, the 30 raw matrices hold 47,325,684 barcodes, of which 1,777,900 were tested and 620,233 called cells.

Time and peak memory against the workflow's jobs. The jobs ran the whole `emptydrops.R`: `read10xCounts`, `emptyDrops`, `logNormCounts` and `as.Seurat`, the chain with `RunUMAP`, and `saveRDS` and the matrix, from `sacct`. scrust ran the whole rule in one process, reading the raw matrix and writing its files:

| Tier | Samples | Workflow / scrust, time (median, range) | scrust / workflow, peak (median, max) | scrust, total | Workflow, total |
|---|---|---|---|---|---|
| P | 6 | 7.6× (6.4–13.1×) | 0.15 (0.31) | 0.13 h | 0.92 h |
| F | 24 | 8.7× (5.0–17.8×) | 0.11 (0.29) | 0.28 h | 2.34 h |
| all | 30 | 8.6× (5.0–17.8×) | 0.12 (0.31) | 0.41 h | 3.26 h |

The five samples whose jobs peaked highest:

| Sample | Cells | scrust | Workflow job |
|---|---|---|---|
| sscovelli | 79,409 | 158 s, 3.50 GiB | 1,155 s, 56.16 GiB |
| chickenamygdala | 47,621 | 65 s, 1.87 GiB | 559 s, 35.29 GiB |
| eberryi | 51,873 | 74 s, 2.31 GiB | 591 s, 34.35 GiB |
| amellifera | 72,702 | 160 s, 4.51 GiB | 1,075 s, 34.28 GiB |
| raegyptiacus | 36,863 | 112 s, 3.32 GiB | 753 s, 28.31 GiB |

scrust ran at 8 threads; the workflow's jobs ran on one CPU. The benchmark below compares them at matched settings.

### The benchmark

[docs/benchmarks.md](../benchmarks.md#emptydrops-m32) has the tables, made by the harness in [`validation/benchmark/`](../../validation/benchmark/README.md) with its method unchanged:
- the six tier-P samples, three repeats each, inputs evicted from the page cache, the production profile, 8480CL nodes;
- R runs `emptydrops.R` as the workflow's rerun ran it (pipeline `eafeafe`; marker-annotated copies in `validation/benchmark/workflow_emptydrops/`, checked byte for byte against the sources), on 1 CPU;
- Rust runs `scrust-7a78e77` at 1 and 32 threads: `scrust emptydrops`, `scrust cluster --log-norm-counts --export` on its `cells/`, and the whole rule in one process (`--cluster --cluster-export`).

| Check | Runs | Result |
|---|---|---|
| R: the clusters against the rerun's job log; the called cells' matrix against the rerun's `_emptydrops_filtered_matrix/`, file by file; the `.rds` size against the rerun's | 18 | **same**; `.rds` within 8 bytes |
| Rust: exit code; emptyDrops' files against R's production direct runs (M27, `scrust validate emptydrops`); the one-process route's `cells/` and `cells_clusters/` against the two commands' files | 108 runs, 648 comparisons | **identical** |

At one thread, emptyDrops alone takes 1.6–6.6× less CPU time than R and 3.1–6.1× less memory. The whole rule in one process takes 1.8–3.6× less CPU time and 3.8–18× less memory (R peaks at 3.2–61 GiB, Rust at 0.24–4.5 GiB), and finishes 6.4–14× sooner at 32 threads. The pilots (repeat 0, on SRR18256555) are left out of the tables.

**To look into:** at 32 threads the whole rule uses 1.5–3.6× its one-thread CPU time, far more than the chain's 3–20% in the first benchmark. The table script reads each run's totals only, so where the extra CPU goes was not measured.

### The guide

- **New page:** [`docs/guide/emptydrops.md`](../guide/emptydrops.md): the inputs and every option, every output file with its role, format and columns, `summary.json`, the clustering and the saved object's own parts, and how to read each file with standard readers and with the loaders.
- **Updated pages:**
  - [`chaining.md`](../guide/chaining.md): which outputs feed which tools (the raw matrix, `cells/`); the whole rule in one process, with its schematic; SoupX and decontX reading `cells/`, as an example that runs; the route for `emptydrops.R`;
  - [`cluster.md`](../guide/cluster.md): `--log-norm-counts`, `sizeFactor` and `rna_logcounts.mtx.gz`, which M31 added, and where the loaders put them;
  - the guide's index and its two schematics, and [`validate.md`](../guide/validate.md) (`scrust validate emptydrops`).
- **The checks,** as M14b set them up, with binary `scrust-7a78e77` (label `m32-7a78e77`):
  - [`m14b_runs.sbatch`](../../validation/slurm/m14b_runs.sbatch) ran every command line the guide shows in both profiles (jobs 1959623 and 1959625). The new runs use the workflow's test raw matrix (`raw/`, the committed tier-T fixture), and `ed_cl/cells_clusters/` equals the two commands' `ed_cells_cl/` (32 of 32 files identical in both profiles);
  - [`m14b_examples.sbatch`](../../validation/slurm/m14b_examples.sbatch) ran its R, Python and shell examples as written: 41 of 41 in both profiles (jobs 1959949 and 1959953);
  - [`render_mermaid.sh`](../../validation/docs/render_mermaid.sh) rendered its five diagrams;
  - [`check_docs.py`](../../validation/python/check_docs.py) passes all 1,445 checks, none failing ([`emptydrops_m32_guide.tsv`](emptydrops_m32_guide.tsv)).
- **The checker's additions:** the page and its runs (`ed`, `ed_fdr01`, `ed_cl`) in `PAGES`, and the new nested output and the second command's output on `cluster.md`.

### Notes

- **No new R reference runs.** The benchmark's R runs are timings of the workflow's script, checked against the rerun's saved outputs, as M26's were. The panel compares with the saved outputs and M27's exports.
- **No Rust code changed.** The panel, the benchmark and the guide ran main's binary at M31's merge (`7a78e77`).
- **The manifest's description of `metadata.tsv`** in `scrust cluster`'s output does not mention `sizeFactor`, which M31 added. The column itself and the guide are right; the description string is a small fix for later.
- **Records:**
  - `[emptydrops.M32_panel]` in `validation/tolerances.toml`;
  - the manifest's M32 section (`validation/python/m32_manifest.py`);
  - [`emptydrops_m32.tsv`](emptydrops_m32.tsv) and [`emptydrops_m32_guide.tsv`](emptydrops_m32_guide.tsv);
  - `docs/benchmarks.md` and the harness's README.
