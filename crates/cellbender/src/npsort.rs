//! numpy 1.21.6's default sort (`kind='quicksort'`, an introsort) of 1-D contiguous int64 and float64
//! arrays (milestone M49, docs/PLAN.md Part H): `np.sort` and `np.argsort`, bit for bit, including the
//! order numpy's unstable quicksort leaves ties in. CellBender 0.3.2 orders droplets with
//! `np.argsort(umi_counts)[::-1]`, and among the many droplets with equal counts this order decides which
//! barcodes are analysed.
//!
//! Ported statement by statement from numpy v1.21.6 (Copyright (c) 2005-2021, NumPy Developers;
//! BSD-3-Clause; NOTICE):
//! - `numpy/core/src/npysort/quicksort.c.src`: `quicksort_<suff>` and `aquicksort_<suff>`, with
//!   `PYA_QS_STACK` (`NPY_BITSOF_INTP * 2`, 128 on x86-64) and `SMALL_QUICKSORT` (15);
//! - `numpy/core/src/npysort/heapsort.c.src`: `heapsort_<suff>` and `aheapsort_<suff>`, the fallback when
//!   the depth limit runs out;
//! - `numpy/core/src/npysort/npysort_common.h`: `LONG_LT` (`a < b`) and `DOUBLE_LT`
//!   (`a < b || (b != b && a == a)`: NaNs sort last; -0.0 and 0.0 are equal);
//! - `numpy/core/src/common/npy_sort.h.src`: `npy_get_msb`, the depth limit `2 * floor(log2(num))`.
//!
//! Dispatch in v1.21.6: `PyArray_Sort` and `PyArray_ArgSort` (`numpy/core/src/multiarray/
//! item_selection.c`) take `descr->f->sort[NPY_QUICKSORT]` and `argsort[NPY_QUICKSORT]`, which
//! `arraytypes.c.src` sets to `quicksort_<suff>` and `aquicksort_<suff>`. int64 is `npy_long` on Linux
//! x86-64 (`suff` = `long`, `LONG_LT`), float64 is `npy_double` (`DOUBLE_LT`). There are no SIMD sorts in
//! 1.21.6 (x86-simd-sort came with 1.25). `_new_argsortlike` fills the index array with the identity
//! before the call, and for `N <= 1` returns zeros without calling it (the same result).

/// `PYA_QS_STACK`: `NPY_BITSOF_INTP * 2` on a 64-bit platform.
const PYA_QS_STACK: usize = 128;
/// `SMALL_QUICKSORT`.
const SMALL_QUICKSORT: isize = 15;

/// `npy_get_msb`: the index of the highest set bit (0 for 0 and 1).
fn npy_get_msb(mut unum: usize) -> i32 {
    let mut depth_limit = 0;
    loop {
        unum >>= 1;
        if unum == 0 {
            break;
        }
        depth_limit += 1;
    }
    depth_limit
}

/// The comparison numpy's sorts use for a type (`<TYPE>_LT`).
trait NpLt: Copy {
    fn lt(a: Self, b: Self) -> bool;
}

impl NpLt for i64 {
    /// `LONG_LT`.
    #[inline(always)]
    fn lt(a: i64, b: i64) -> bool {
        a < b
    }
}

impl NpLt for f64 {
    /// `DOUBLE_LT`: NaN is greater than every number, and not less than NaN.
    #[inline(always)]
    #[allow(clippy::eq_op)]
    fn lt(a: f64, b: f64) -> bool {
        a < b || (b != b && a == a)
    }
}

/// `heapsort_<suff>` on `s[start .. start + n]`.
fn heapsort<T: NpLt>(s: &mut [T], start: usize, n: isize) {
    // "The array needs to be offset by one for heapsort indexing": a[k] is s[start + k - 1].
    let base = start as isize - 1;
    let ix = |k: isize| (base + k) as usize;
    let mut n = n;
    let mut l = n >> 1;
    while l > 0 {
        let tmp = s[ix(l)];
        let mut i = l;
        let mut j = l << 1;
        while j <= n {
            if j < n && T::lt(s[ix(j)], s[ix(j + 1)]) {
                j += 1;
            }
            if T::lt(tmp, s[ix(j)]) {
                s[ix(i)] = s[ix(j)];
                i = j;
                j += j;
            } else {
                break;
            }
        }
        s[ix(i)] = tmp;
        l -= 1;
    }
    while n > 1 {
        let tmp = s[ix(n)];
        s[ix(n)] = s[ix(1)];
        n -= 1;
        let mut i = 1;
        let mut j = 2;
        while j <= n {
            if j < n && T::lt(s[ix(j)], s[ix(j + 1)]) {
                j += 1;
            }
            if T::lt(tmp, s[ix(j)]) {
                s[ix(i)] = s[ix(j)];
                i = j;
                j += j;
            } else {
                break;
            }
        }
        s[ix(i)] = tmp;
    }
}

/// `aheapsort_<suff>` on `tosort[start .. start + n]`, comparing `v[tosort[k]]`.
fn aheapsort<T: NpLt>(v: &[T], tosort: &mut [usize], start: usize, n: isize) {
    let base = start as isize - 1;
    let ix = |k: isize| (base + k) as usize;
    let a = tosort;
    let mut n = n;
    let mut l = n >> 1;
    while l > 0 {
        let tmp = a[ix(l)];
        let mut i = l;
        let mut j = l << 1;
        while j <= n {
            if j < n && T::lt(v[a[ix(j)]], v[a[ix(j + 1)]]) {
                j += 1;
            }
            if T::lt(v[tmp], v[a[ix(j)]]) {
                a[ix(i)] = a[ix(j)];
                i = j;
                j += j;
            } else {
                break;
            }
        }
        a[ix(i)] = tmp;
        l -= 1;
    }
    while n > 1 {
        let tmp = a[ix(n)];
        a[ix(n)] = a[ix(1)];
        n -= 1;
        let mut i = 1;
        let mut j = 2;
        while j <= n {
            if j < n && T::lt(v[a[ix(j)]], v[a[ix(j + 1)]]) {
                j += 1;
            }
            if T::lt(v[tmp], v[a[ix(j)]]) {
                a[ix(i)] = a[ix(j)];
                i = j;
                j += j;
            } else {
                break;
            }
        }
        a[ix(i)] = tmp;
    }
}

/// `quicksort_<suff>`: the pointers `pl`, `pr`, ... are indices into `s`.
fn quicksort<T: NpLt>(s: &mut [T]) {
    let num = s.len() as isize;
    let mut pl: isize = 0;
    let mut pr: isize = num - 1;
    let mut stack = [0isize; PYA_QS_STACK];
    let mut sptr = 0usize;
    let mut depth = [0i32; PYA_QS_STACK];
    let mut psdepth = 0usize;
    let mut cdepth = npy_get_msb(num as usize) * 2;
    let at = |p: isize| p as usize;

    loop {
        if cdepth < 0 {
            heapsort(s, at(pl), pr - pl + 1);
        } else {
            while (pr - pl) > SMALL_QUICKSORT {
                // quicksort partition
                let pm = pl + ((pr - pl) >> 1);
                if T::lt(s[at(pm)], s[at(pl)]) {
                    s.swap(at(pm), at(pl));
                }
                if T::lt(s[at(pr)], s[at(pm)]) {
                    s.swap(at(pr), at(pm));
                }
                if T::lt(s[at(pm)], s[at(pl)]) {
                    s.swap(at(pm), at(pl));
                }
                let vp = s[at(pm)];
                let mut pi = pl;
                let mut pj = pr - 1;
                s.swap(at(pm), at(pj));
                loop {
                    loop {
                        pi += 1;
                        if !T::lt(s[at(pi)], vp) {
                            break;
                        }
                    }
                    loop {
                        pj -= 1;
                        if !T::lt(vp, s[at(pj)]) {
                            break;
                        }
                    }
                    if pi >= pj {
                        break;
                    }
                    s.swap(at(pi), at(pj));
                }
                let pk = pr - 1;
                s.swap(at(pi), at(pk));
                // push largest partition on stack
                if pi - pl < pr - pi {
                    stack[sptr] = pi + 1;
                    stack[sptr + 1] = pr;
                    sptr += 2;
                    pr = pi - 1;
                } else {
                    stack[sptr] = pl;
                    stack[sptr + 1] = pi - 1;
                    sptr += 2;
                    pl = pi + 1;
                }
                cdepth -= 1;
                depth[psdepth] = cdepth;
                psdepth += 1;
            }

            // insertion sort
            let mut pi = pl + 1;
            while pi <= pr {
                let vp = s[at(pi)];
                let mut pj = pi;
                let mut pk = pi - 1;
                while pj > pl && T::lt(vp, s[at(pk)]) {
                    s[at(pj)] = s[at(pk)];
                    pj -= 1;
                    pk -= 1;
                }
                s[at(pj)] = vp;
                pi += 1;
            }
        }
        // stack_pop:
        if sptr == 0 {
            break;
        }
        sptr -= 1;
        pr = stack[sptr];
        sptr -= 1;
        pl = stack[sptr];
        psdepth -= 1;
        cdepth = depth[psdepth];
    }
}

/// `aquicksort_<suff>`: sorts the indices `tosort` by `v[tosort[k]]`.
fn aquicksort<T: NpLt>(v: &[T], tosort: &mut [usize]) {
    let num = tosort.len() as isize;
    let mut pl: isize = 0;
    let mut pr: isize = num - 1;
    let mut stack = [0isize; PYA_QS_STACK];
    let mut sptr = 0usize;
    let mut depth = [0i32; PYA_QS_STACK];
    let mut psdepth = 0usize;
    let mut cdepth = npy_get_msb(num as usize) * 2;
    let at = |p: isize| p as usize;
    let t = tosort;

    loop {
        if cdepth < 0 {
            aheapsort(v, t, at(pl), pr - pl + 1);
        } else {
            while (pr - pl) > SMALL_QUICKSORT {
                // quicksort partition
                let pm = pl + ((pr - pl) >> 1);
                if T::lt(v[t[at(pm)]], v[t[at(pl)]]) {
                    t.swap(at(pm), at(pl));
                }
                if T::lt(v[t[at(pr)]], v[t[at(pm)]]) {
                    t.swap(at(pr), at(pm));
                }
                if T::lt(v[t[at(pm)]], v[t[at(pl)]]) {
                    t.swap(at(pm), at(pl));
                }
                let vp = v[t[at(pm)]];
                let mut pi = pl;
                let mut pj = pr - 1;
                t.swap(at(pm), at(pj));
                loop {
                    loop {
                        pi += 1;
                        if !T::lt(v[t[at(pi)]], vp) {
                            break;
                        }
                    }
                    loop {
                        pj -= 1;
                        if !T::lt(vp, v[t[at(pj)]]) {
                            break;
                        }
                    }
                    if pi >= pj {
                        break;
                    }
                    t.swap(at(pi), at(pj));
                }
                let pk = pr - 1;
                t.swap(at(pi), at(pk));
                // push largest partition on stack
                if pi - pl < pr - pi {
                    stack[sptr] = pi + 1;
                    stack[sptr + 1] = pr;
                    sptr += 2;
                    pr = pi - 1;
                } else {
                    stack[sptr] = pl;
                    stack[sptr + 1] = pi - 1;
                    sptr += 2;
                    pl = pi + 1;
                }
                cdepth -= 1;
                depth[psdepth] = cdepth;
                psdepth += 1;
            }

            // insertion sort
            let mut pi = pl + 1;
            while pi <= pr {
                let vi = t[at(pi)];
                let vp = v[vi];
                let mut pj = pi;
                let mut pk = pi - 1;
                while pj > pl && T::lt(vp, v[t[at(pk)]]) {
                    t[at(pj)] = t[at(pk)];
                    pj -= 1;
                    pk -= 1;
                }
                t[at(pj)] = vi;
                pi += 1;
            }
        }
        // stack_pop:
        if sptr == 0 {
            break;
        }
        sptr -= 1;
        pr = stack[sptr];
        sptr -= 1;
        pl = stack[sptr];
        psdepth -= 1;
        cdepth = depth[psdepth];
    }
}

fn argsort<T: NpLt>(v: &[T]) -> Vec<usize> {
    let mut tosort: Vec<usize> = (0..v.len()).collect();
    if v.len() > 1 {
        aquicksort(v, &mut tosort);
    }
    tosort
}

/// `np.argsort(v)` (default `kind='quicksort'`) for a 1-D int64 array: numpy 1.21.6's permutation,
/// ties included.
pub fn argsort_i64(v: &[i64]) -> Vec<usize> {
    argsort(v)
}

/// `np.argsort(v)` (default `kind='quicksort'`) for a 1-D float64 array: numpy 1.21.6's permutation,
/// ties, NaNs (last) and signed zeros (equal) included.
pub fn argsort_f64(v: &[f64]) -> Vec<usize> {
    argsort(v)
}

/// `np.sort(v)` (default `kind='quicksort'`) for a 1-D int64 array, in place.
pub fn sort_i64(v: &mut [i64]) {
    quicksort(v)
}

/// `np.sort(v)` (default `kind='quicksort'`) for a 1-D float64 array, in place: numpy 1.21.6's order,
/// which keeps the bits it leaves in each place (where -0.0 and 0.0 end up, which NaN payload where).
pub fn sort_f64(v: &mut [f64]) {
    quicksort(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn msb() {
        assert_eq!(npy_get_msb(0), 0);
        assert_eq!(npy_get_msb(1), 0);
        assert_eq!(npy_get_msb(2), 1);
        assert_eq!(npy_get_msb(17), 4);
        assert_eq!(npy_get_msb(1 << 20), 20);
    }

    #[test]
    fn small_is_sorted() {
        let mut v = vec![3i64, 1, 2, 1, 0];
        sort_i64(&mut v);
        assert_eq!(v, vec![0, 1, 1, 2, 3]);
        assert_eq!(argsort_i64(&[]), Vec::<usize>::new());
        assert_eq!(argsort_i64(&[7]), vec![0]);
    }
}
