//! The C++ standard library as xgboost 3.2.0.1 uses it (milestone M19, docs/PLAN.md D2, D3): libstdc++'s
//! `std::mt19937`, its `std::generate_canonical<double, 53>` and `std::bernoulli_distribution` (ColMaker's
//! row subsampling), and `std::ostream` output of a double in `fixed` notation (the evaluation strings of
//! `Learner::EvalOneIter`, which R parses back).
//!
//! `generate_canonical` is the definition libstdc++ had before P0952 (GCC up to 15; GCC 16 keeps it under
//! `_GLIBCXX_USE_OLD_GENERATE_CANONICAL`, "to reproduce old results"): the installed xgboost
//! (`libxgboost.so` and the R package's `xgboost.so`) was compiled by conda-forge's GCC 14.3.0, so that
//! is the one R's runs use. Checked against vectors from the R env's g++ with that macro set
//! (`validation/cxx/q0_std_vectors.cc`).

/// `std::mt19937`: the 32-bit Mersenne Twister with the standard's parameters.
#[derive(Clone, Debug)]
pub struct Mt19937 {
    x: [u32; 624],
    i: usize,
}

impl Mt19937 {
    /// `std::mt19937(seed)` / `seed(seed)`: the standard's initialisation from one value.
    pub fn new(seed: u32) -> Mt19937 {
        let mut x = [0u32; 624];
        x[0] = seed;
        for i in 1..624 {
            x[i] = 1812433253u32.wrapping_mul(x[i - 1] ^ (x[i - 1] >> 30)).wrapping_add(i as u32);
        }
        Mt19937 { x, i: 624 }
    }

    /// The default-constructed engine (`default_seed` 5489).
    pub fn default_seeded() -> Mt19937 {
        Mt19937::new(5489)
    }

    fn gen_rand(&mut self) {
        const UPPER: u32 = 0x8000_0000;
        const LOWER: u32 = 0x7fff_ffff;
        const A: u32 = 0x9908_b0df;
        for k in 0..624 {
            let y = (self.x[k] & UPPER) | (self.x[(k + 1) % 624] & LOWER);
            let mut v = self.x[(k + 397) % 624] ^ (y >> 1);
            if y & 1 != 0 {
                v ^= A;
            }
            self.x[k] = v;
        }
        self.i = 0;
    }

    /// `operator()()`: the next 32-bit output.
    pub fn next_u32(&mut self) -> u32 {
        if self.i >= 624 {
            self.gen_rand();
        }
        let mut z = self.x[self.i];
        self.i += 1;
        z ^= z >> 11;
        z ^= (z << 7) & 0x9d2c_5680;
        z ^= (z << 15) & 0xefc6_0000;
        z ^= z >> 18;
        z
    }

    /// `discard(n)`.
    pub fn discard(&mut self, n: u64) {
        for _ in 0..n {
            self.next_u32();
        }
    }
}

/// `std::generate_canonical<double, 53>(mt19937&)`, pre-P0952: two outputs, `sum = g1 + g2 * 2^32`
/// rounded to double, divided by 2^64; a result of 1 becomes `nextafter(1, 0)`.
pub fn generate_canonical(g: &mut Mt19937) -> f64 {
    const R: f64 = 4294967296.0; // max - min + 1 = 2^32, exact as long double and as double
    let mut sum = 0.0f64;
    let mut tmp = 1.0f64;
    for _ in 0..2 {
        sum += g.next_u32() as f64 * tmp;
        tmp *= R;
    }
    let ret = sum / tmp;
    if ret >= 1.0 {
        // std::nextafter(1.0, 0.0)
        return f64::from_bits(1.0f64.to_bits() - 1);
    }
    ret
}

/// `std::bernoulli_distribution(p)(g)`: `generate_canonical(g) < p`.
pub fn bernoulli(g: &mut Mt19937, p: f64) -> bool {
    (generate_canonical(g) - 0.0) < p * (1.0 - 0.0)
}

/// `os << std::setiosflags(std::ios::fixed) << x` with `os.precision(prec)`: libstdc++ formats through
/// `vsnprintf("%.*f", prec, x)`, which glibc rounds exactly (the binary value's full decimal expansion,
/// ties to even); `inf`, `-inf`, `nan` (or `-nan`) as glibc writes them.
pub fn fixed(x: f64, prec: usize) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan".into() } else { "nan".into() };
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf".into() } else { "inf".into() };
    }
    let neg = x.is_sign_negative();
    let digits = exact_fixed_digits(x.abs(), prec);
    let (int_part, frac_part) = digits.split_at(digits.len() - prec);
    let int_part = if int_part.is_empty() { "0" } else { int_part };
    let mut s = String::with_capacity(int_part.len() + prec + 2);
    if neg {
        s.push('-');
    }
    s.push_str(int_part);
    if prec > 0 {
        s.push('.');
        s.push_str(frac_part);
    }
    s
}

/// `fixed(x, 17)`: `std::numeric_limits<double>::max_digits10` digits after the point, as `EvalOneIter`
/// writes each metric.
pub fn fixed17(x: f64) -> String {
    fixed(x, 17)
}

/// The decimal digits of `round(x * 10^prec)` (x finite, non-negative), rounded half to even on the exact
/// binary value, without leading zeros beyond those needed for `prec` fractional digits.
fn exact_fixed_digits(x: f64, prec: usize) -> String {
    // x = m * 2^e exactly, m < 2^53.
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i64;
    let frac = bits & ((1u64 << 52) - 1);
    let (m, e) = if exp == 0 { (frac, -1074i64) } else { (frac | (1u64 << 52), exp - 1075) };
    // value * 10^prec = m * 2^e * 10^prec = num / den, as big integers (base 10^9 limbs).
    let mut num = BigU::from_u64(m);
    num.mul_pow10(prec);
    let mut den = BigU::from_u64(1);
    if e >= 0 {
        num.shl(e as usize);
    } else {
        den.shl((-e) as usize);
    }
    let (q, r) = num.divrem(&den);
    // round half to even: compare 2r with den
    let mut r2 = r;
    r2.shl(1);
    let mut q = q;
    match r2.cmp(&den) {
        std::cmp::Ordering::Greater => q.add_small(1),
        std::cmp::Ordering::Equal => {
            if q.is_odd() {
                q.add_small(1)
            }
        }
        std::cmp::Ordering::Less => {}
    }
    let mut s = q.to_decimal();
    if s.len() < prec + 1 {
        s = "0".repeat(prec + 1 - s.len()) + &s;
    }
    s
}

/// A minimal unsigned big integer (little-endian base-2^32 limbs), enough for exact fixed formatting.
#[derive(Clone, Debug, PartialEq, Eq)]
struct BigU {
    limbs: Vec<u32>,
}

impl BigU {
    fn from_u64(v: u64) -> BigU {
        let mut b = BigU { limbs: vec![v as u32, (v >> 32) as u32] };
        b.trim();
        b
    }

    fn trim(&mut self) {
        while self.limbs.len() > 1 && *self.limbs.last().unwrap() == 0 {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.limbs.push(0);
        }
    }

    fn is_zero(&self) -> bool {
        self.limbs.iter().all(|&l| l == 0)
    }

    fn is_odd(&self) -> bool {
        self.limbs[0] & 1 == 1
    }

    fn mul_small(&mut self, k: u32) {
        let mut carry = 0u64;
        for l in self.limbs.iter_mut() {
            let v = *l as u64 * k as u64 + carry;
            *l = v as u32;
            carry = v >> 32;
        }
        if carry > 0 {
            self.limbs.push(carry as u32);
        }
    }

    fn add_small(&mut self, k: u32) {
        let mut carry = k as u64;
        for l in self.limbs.iter_mut() {
            if carry == 0 {
                break;
            }
            let v = *l as u64 + carry;
            *l = v as u32;
            carry = v >> 32;
        }
        if carry > 0 {
            self.limbs.push(carry as u32);
        }
    }

    fn mul_pow10(&mut self, p: usize) {
        let mut p = p;
        while p >= 9 {
            self.mul_small(1_000_000_000);
            p -= 9;
        }
        if p > 0 {
            self.mul_small(10u32.pow(p as u32));
        }
    }

    fn shl(&mut self, n: usize) {
        let words = n / 32;
        let bits = n % 32;
        if bits > 0 {
            let mut carry = 0u32;
            for l in self.limbs.iter_mut() {
                let v = (*l << bits) | carry;
                carry = *l >> (32 - bits);
                *l = v;
            }
            if carry > 0 {
                self.limbs.push(carry);
            }
        }
        if words > 0 {
            let mut v = vec![0u32; words];
            v.extend_from_slice(&self.limbs);
            self.limbs = v;
        }
        self.trim();
    }

    fn cmp(&self, o: &BigU) -> std::cmp::Ordering {
        let (a, b) = (&self.limbs, &o.limbs);
        if a.len() != b.len() {
            return a.len().cmp(&b.len());
        }
        for i in (0..a.len()).rev() {
            if a[i] != b[i] {
                return a[i].cmp(&b[i]);
            }
        }
        std::cmp::Ordering::Equal
    }

    fn sub_assign(&mut self, o: &BigU) {
        let mut borrow = 0i64;
        for i in 0..self.limbs.len() {
            let v = self.limbs[i] as i64 - borrow - *o.limbs.get(i).unwrap_or(&0) as i64;
            if v < 0 {
                self.limbs[i] = (v + (1i64 << 32)) as u32;
                borrow = 1;
            } else {
                self.limbs[i] = v as u32;
                borrow = 0;
            }
        }
        self.trim();
    }

    /// Schoolbook binary long division: (quotient, remainder).
    fn divrem(&self, d: &BigU) -> (BigU, BigU) {
        let nbits = self.limbs.len() * 32;
        let mut q = BigU { limbs: vec![0; self.limbs.len()] };
        let mut r = BigU::from_u64(0);
        for i in (0..nbits).rev() {
            r.shl(1);
            if (self.limbs[i / 32] >> (i % 32)) & 1 == 1 {
                r.limbs[0] |= 1;
            }
            if r.cmp(d) != std::cmp::Ordering::Less {
                r.sub_assign(d);
                q.limbs[i / 32] |= 1 << (i % 32);
            }
        }
        q.trim();
        (q, r)
    }

    fn to_decimal(&self) -> String {
        if self.is_zero() {
            return "0".into();
        }
        let mut v = self.clone();
        let mut chunks = Vec::new();
        while !v.is_zero() {
            let mut rem = 0u64;
            for l in v.limbs.iter_mut().rev() {
                let cur = (rem << 32) | *l as u64;
                *l = (cur / 1_000_000_000) as u32;
                rem = cur % 1_000_000_000;
            }
            v.trim();
            chunks.push(rem as u32);
        }
        let mut s = chunks.last().unwrap().to_string();
        for c in chunks.iter().rev().skip(1) {
            s.push_str(&format!("{c:09}"));
        }
        s
    }
}

/// `std::sort(first, last, comp)` as libstdc++ defines it (`bits/stl_algo.h`, `bits/stl_heap.h`; the same
/// in GCC 14.3, which compiled the installed xgboost, and GCC 16): introsort with the median of three
/// moved to the front, the unguarded partition, a depth limit of `2 * floor(log2(n))` before heapsort,
/// and the final insertion sort with the threshold 16. It is not stable, so the order of equal elements
/// is this algorithm's; xgboost sorts each feature column with it (`SparsePage::SortRows`, by value
/// only), and that order decides the order of ColMaker's sums (milestone M22). Checked against the R
/// env's g++ (`validation/cxx/q6_std_sort.cc`).
pub fn sort_by<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], mut less: F) {
    let n = v.len();
    if n == 0 {
        return;
    }
    let lg = (usize::BITS - 1 - n.leading_zeros()) as usize;
    introsort_loop(v, 0, n, 2 * lg, &mut less);
    final_insertion_sort(v, 0, n, &mut less);
}

const S_THRESHOLD: usize = 16;

fn introsort_loop<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, mut last: usize, mut depth: usize, less: &mut F) {
    while last - first > S_THRESHOLD {
        if depth == 0 {
            heap_select(v, first, last, last, less);
            sort_heap(v, first, last, less);
            return;
        }
        depth -= 1;
        let cut = unguarded_partition_pivot(v, first, last, less);
        introsort_loop(v, cut, last, depth, less);
        last = cut;
    }
}

fn move_median_to_first<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], result: usize, a: usize, b: usize, c: usize, less: &mut F) {
    if less(&v[a], &v[b]) {
        if less(&v[b], &v[c]) {
            v.swap(result, b);
        } else if less(&v[a], &v[c]) {
            v.swap(result, c);
        } else {
            v.swap(result, a);
        }
    } else if less(&v[a], &v[c]) {
        v.swap(result, a);
    } else if less(&v[b], &v[c]) {
        v.swap(result, c);
    } else {
        v.swap(result, b);
    }
}

fn unguarded_partition<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], mut first: usize, mut last: usize, pivot: usize, less: &mut F) -> usize {
    loop {
        while less(&v[first], &v[pivot]) {
            first += 1;
        }
        last -= 1;
        while less(&v[pivot], &v[last]) {
            last -= 1;
        }
        if first >= last {
            return first;
        }
        v.swap(first, last);
        first += 1;
    }
}

fn unguarded_partition_pivot<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, last: usize, less: &mut F) -> usize {
    let mid = first + (last - first) / 2;
    move_median_to_first(v, first, first + 1, mid, last - 1, less);
    unguarded_partition(v, first + 1, last, first, less)
}

fn unguarded_linear_insert<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], mut last: usize, less: &mut F) {
    let val = v[last];
    let mut next = last - 1;
    while less(&val, &v[next]) {
        v[last] = v[next];
        last = next;
        next -= 1;
    }
    v[last] = val;
}

fn insertion_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, last: usize, less: &mut F) {
    if first == last {
        return;
    }
    for i in first + 1..last {
        if less(&v[i], &v[first]) {
            let val = v[i];
            v.copy_within(first..i, first + 1);
            v[first] = val;
        } else {
            unguarded_linear_insert(v, i, less);
        }
    }
}

fn final_insertion_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, last: usize, less: &mut F) {
    if last - first > S_THRESHOLD {
        insertion_sort(v, first, first + S_THRESHOLD, less);
        for i in first + S_THRESHOLD..last {
            unguarded_linear_insert(v, i, less);
        }
    } else {
        insertion_sort(v, first, last, less);
    }
}

// The heap, on v[first..], with distances from `first`.
fn adjust_heap<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, mut hole: usize, len: usize, value: T, less: &mut F) {
    let top = hole;
    let mut second = hole;
    while len >= 1 && second < (len - 1) / 2 {
        second = 2 * (second + 1);
        if less(&v[first + second], &v[first + second - 1]) {
            second -= 1;
        }
        v[first + hole] = v[first + second];
        hole = second;
    }
    if len & 1 == 0 && second == (len - 2) / 2 {
        second = 2 * (second + 1);
        v[first + hole] = v[first + second - 1];
        hole = second - 1;
    }
    // __push_heap
    while hole > top {
        let parent = (hole - 1) / 2;
        if !less(&v[first + parent], &value) {
            break;
        }
        v[first + hole] = v[first + parent];
        hole = parent;
    }
    v[first + hole] = value;
}

fn make_heap<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, last: usize, less: &mut F) {
    let len = last - first;
    if len < 2 {
        return;
    }
    let mut parent = (len - 2) / 2;
    loop {
        let value = v[first + parent];
        adjust_heap(v, first, parent, len, value, less);
        if parent == 0 {
            return;
        }
        parent -= 1;
    }
}

fn pop_heap<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, last: usize, result: usize, less: &mut F) {
    let value = v[result];
    v[result] = v[first];
    adjust_heap(v, first, 0, last - first, value, less);
}

fn heap_select<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, middle: usize, last: usize, less: &mut F) {
    make_heap(v, first, middle, less);
    for i in middle..last {
        if less(&v[i], &v[first]) {
            pop_heap(v, first, middle, i, less);
        }
    }
}

fn sort_heap<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], first: usize, mut last: usize, less: &mut F) {
    while last - first > 1 {
        last -= 1;
        pop_heap(v, first, last, last, less);
    }
}

/// `std::partial_sort(first, last, last, comp)`: libstdc++'s heapsort (`__heap_select`, then
/// `__sort_heap`), which `sort_by` falls back on past its depth limit; public for its test.
pub fn heap_sort_by<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], mut less: F) {
    let n = v.len();
    heap_select(v, 0, n, n, &mut less);
    sort_heap(v, 0, n, &mut less);
}
