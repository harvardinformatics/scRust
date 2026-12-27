//! numpy 1.21.6's float64 `np.log` and `np.exp` as they run in CellBender 0.3.2's image on the
//! cluster's AVX512F nodes (docs/PLAN.md Part H, M49), bit for bit.
//!
//! Ported from numpy v1.21.6 (Copyright (c) 2005-2021, NumPy Developers; BSD-3-Clause, NOTICE):
//! - `numpy/core/src/umath/loops_exponent_log.dispatch.c.src`: `AVX512F_exp_DOUBLE` and
//!   `AVX512F_log_DOUBLE`, which `DOUBLE_exp` and `DOUBLE_log` call when the output is contiguous
//!   (`IS_OUTPUT_BLOCKABLE_UNARY`), and their helpers (`avx512_permute_x4var_pd`,
//!   `avx512_permute_x8var_pd`);
//! - `numpy/core/src/umath/npy_simd_data.h`: the constants and the tables `EXP_Table_top`,
//!   `EXP_Table_tail`, `LOG_TABLE_TOP` and `LOG_TABLE_TAIL`, copied below as bit patterns.
//!
//! Each SIMD lane is independent, so the port is the per-lane algorithm, in scalar code:
//! `_mm512_fmadd_pd` is `f64::mul_add` (one rounding, as the instruction), `_mm512_scalef_pd` is
//! [`scalef`]. The tail of an array (masked lanes), strided input (a gather), a 0-d array, a numpy
//! scalar and an int64 array (cast through a buffer) all give the same values: checked in the image
//! (M49). Only a strided *output* (`out=x[::2]`) leaves this path for glibc's `log`/`exp`.
//!
//! `AVX512F_log_DOUBLE` hands x in (1 - 2^-4, 1 + 0x1.09p-4) to `npy_log`, the C library's `log`:
//! in the image that is glibc 2.27's IBM Accurate Mathematical Library `log`, correctly rounded
//! (it falls back to multiple precision). It differs from glibc 2.28's and later, so it is not called
//! here: [`log_near1`] computes the correctly rounded value itself (a double-double series checked
//! with Ziv's test, and a 256-bit fixed-point series when the test cannot decide).

// ---- npy_simd_data.h: the constants of float64 exp -------------------------------------------
/// NPY_RINT_CVT_MAGIC, 0x1.8p52
const RINT_CVT_MAGIC: u64 = 0x4338000000000000;
/// NPY_INV_LN2_MUL_32, 0x1.71547652b82fep+5
const INV_LN2_MUL_32: u64 = 0x40471547652B82FE;
/// NPY_TANG_NEG_L1, -0x1.62e42fefp-6
const TANG_NEG_L1: u64 = 0xBF962E42FEF00000;
/// NPY_TANG_NEG_L2, -0x1.473de6af278edp-39
const TANG_NEG_L2: u64 = 0xBD8473DE6AF278ED;
/// NPY_TANG_A1 .. NPY_TANG_A5: 0x1p-1, 0x1.5555555548f7cp-3, 0x1.5555555545d4ep-5,
/// 0x1.11115b7aa905ep-7, 0x1.6c1728d739765p-10
const TANG_A1: u64 = 0x3FE0000000000000;
const TANG_A2: u64 = 0x3FC5555555548F7C;
const TANG_A3: u64 = 0x3FA5555555545D4E;
const TANG_A4: u64 = 0x3F811115B7AA905E;
const TANG_A5: u64 = 0x3F56C1728D739765;
/// AVX512F_exp_DOUBLE's thresholds: mTH_nearzero 0x1p-54, mTH_max 0x1.62e42fefa39efp+9,
/// mTH_min -0x1.74910d52d3053p+9
const EXP_TH_NEARZERO: u64 = 0x3C90000000000000;
const EXP_TH_MAX: u64 = 0x40862E42FEFA39EF;
const EXP_TH_MIN: u64 = 0xC0874910D52D3053;

// ---- npy_simd_data.h: the constants of float64 log -------------------------------------------
/// NPY_TANG_LOG_A1 .. A4: 0x1.55555555554e6p-4, 0x1.9999999bac6d4p-7, 0x1.2492307f1519fp-9,
/// 0x1.c8034c85dfffp-12
const TANG_LOG_A1: u64 = 0x3FB55555555554E6;
const TANG_LOG_A2: u64 = 0x3F89999999BAC6D4;
const TANG_LOG_A3: u64 = 0x3F62492307F1519F;
const TANG_LOG_A4: u64 = 0x3F3C8034C85DFFF0;
/// NPY_TANG_LOG_LN2HI 0x1.62e42fefa4p-1, NPY_TANG_LOG_LN2LO -0x1.8432a1b0e2634p-43
const TANG_LOG_LN2HI: u64 = 0x3FE62E42FEFA4000;
const TANG_LOG_LN2LO: u64 = 0xBD48432A1B0E2634;
/// AVX512F_log_DOUBLE's mInv64, the bits 0x3f90000000000000 (2^-6)
const LOG_INV64: u64 = 0x3F90000000000000;
/// mTo_glibc_min (1.0 - 0x1p-4) and mTo_glibc_max (1.0 + 0x1.09p-4)
const LOG_TO_GLIBC_MIN: f64 = 0.9375;
const LOG_TO_GLIBC_MAX: f64 = 1.064697265625;

/// NPY_NAN and -NPY_NAN as the image's numpy stores them
const NAN_BITS: u64 = 0x7FF8000000000000;
const NEG_NAN_BITS: u64 = 0xFFF8000000000000;

// ---- npy_simd_data.h: the tables, verbatim ---------------------------------------------------
/// EXP_Table_top: 2^(j/32), its leading bits
const EXP_TABLE_TOP: [u64; 32] = [
    0x3FF0000000000000, 0x3FF059B0D3158540, 0x3FF0B5586CF98900, 0x3FF11301D0125B40,
    0x3FF172B83C7D5140, 0x3FF1D4873168B980, 0x3FF2387A6E756200, 0x3FF29E9DF51FDEC0,
    0x3FF306FE0A31B700, 0x3FF371A7373AA9C0, 0x3FF3DEA64C123400, 0x3FF44E0860618900,
    0x3FF4BFDAD5362A00, 0x3FF5342B569D4F80, 0x3FF5AB07DD485400, 0x3FF6247EB03A5580,
    0x3FF6A09E667F3BC0, 0x3FF71F75E8EC5F40, 0x3FF7A11473EB0180, 0x3FF82589994CCE00,
    0x3FF8ACE5422AA0C0, 0x3FF93737B0CDC5C0, 0x3FF9C49182A3F080, 0x3FFA5503B23E2540,
    0x3FFAE89F995AD380, 0x3FFB7F76F2FB5E40, 0x3FFC199BDD855280, 0x3FFCB720DCEF9040,
    0x3FFD5818DCFBA480, 0x3FFDFC97337B9B40, 0x3FFEA4AFA2A490C0, 0x3FFF50765B6E4540,
];
/// EXP_Table_tail: 2^(j/32), its trailing bits
const EXP_TABLE_TAIL: [u64; 32] = [
    0x0000000000000000, 0x3D0A1D73E2A475B4, 0x3CEEC5317256E308, 0x3CF0A4EBBF1AED93,
    0x3D0D6E6FBE462876, 0x3D053C02DC0144C8, 0x3D0C3360FD6D8E0B, 0x3D009612E8AFAD12,
    0x3CF52DE8D5A46306, 0x3CE54E28AA05E8A9, 0x3D011ADA0911F09F, 0x3D068189B7A04EF8,
    0x3D038EA1CBD7F621, 0x3CBDF0A83C49D86A, 0x3D04AC64980A8C8F, 0x3CD2C7C3E81BF4B7,
    0x3CE921165F626CDD, 0x3D09EE91B8797785, 0x3CDB5F54408FDB37, 0x3CF28ACF88AFAB35,
    0x3CFB5BA7C55A192D, 0x3D027A280E1F92A0, 0x3CF01C7C46B071F3, 0x3CFC8B424491CAF8,
    0x3D06AF439A68BB99, 0x3CDBAA9EC206AD4F, 0x3CFC2220CB12A092, 0x3D048A81E5E8F4A5,
    0x3CDC976816BAD9B8, 0x3CFEB968CAC39ED3, 0x3CF9858F73A18F5E, 0x3C99D3E12DD8A18B,
];
/// LOG_TABLE_TOP: log(1 + k/64), its leading bits
const LOG_TABLE_TOP: [u64; 64] = [
    0x0000000000000000, 0x3F8FC0A8B1000000, 0x3F9F829B0E780000, 0x3FA77458F6340000,
    0x3FAF0A30C0100000, 0x3FB341D7961C0000, 0x3FB6F0D28AE60000, 0x3FBA926D3A4A0000,
    0x3FBE27076E2A0000, 0x3FC0D77E7CD10000, 0x3FC29552F8200000, 0x3FC44D2B6CCB0000,
    0x3FC5FF3070A80000, 0x3FC7AB8902110000, 0x3FC9525A9CF40000, 0x3FCAF3C94E810000,
    0x3FCC8FF7C79B0000, 0x3FCE27076E2B0000, 0x3FCFB9186D5E0000, 0x3FD0A324E2738000,
    0x3FD1675CABAB8000, 0x3FD22941FBCF8000, 0x3FD2E8E2BAE10000, 0x3FD3A64C55698000,
    0x3FD4618BC21C8000, 0x3FD51AAD872E0000, 0x3FD5D1BDBF580000, 0x3FD686C81E9B0000,
    0x3FD739D7F6BC0000, 0x3FD7EAF83B828000, 0x3FD89A3386C18000, 0x3FD947941C210000,
    0x3FD9F323ECBF8000, 0x3FDA9CEC9A9A0000, 0x3FDB44F77BCC8000, 0x3FDBEB4D9DA70000,
    0x3FDC8FF7C79A8000, 0x3FDD32FE7E010000, 0x3FDDD46A04C20000, 0x3FDE744261D68000,
    0x3FDF128F5FAF0000, 0x3FDFAF588F790000, 0x3FE02552A5A5C000, 0x3FE0723E5C1CC000,
    0x3FE0BE72E4254000, 0x3FE109F39E2D4000, 0x3FE154C3D2F4C000, 0x3FE19EE6B467C000,
    0x3FE1E85F5E704000, 0x3FE23130D7BEC000, 0x3FE2795E1289C000, 0x3FE2C0E9ED448000,
    0x3FE307D7334F0000, 0x3FE34E289D9D0000, 0x3FE393E0D3564000, 0x3FE3D9026A714000,
    0x3FE41D8FE8468000, 0x3FE4618BC21C4000, 0x3FE4A4F85DB04000, 0x3FE4E7D811B74000,
    0x3FE52A2D265BC000, 0x3FE56BF9D5B40000, 0x3FE5AD404C358000, 0x3FE5EE02A9240000,
];
/// LOG_TABLE_TAIL: log(1 + k/64), its trailing bits
const LOG_TABLE_TAIL: [u64; 64] = [
    0x0000000000000000, 0xBD5FE0E183092C59, 0x3D2980267C7E09E4, 0xBD62303B9CB0D5E1,
    0x3D662A6617CC9717, 0xBD4717B6B33E44F8, 0xBD62968C836CC8C2, 0x3D6AAC6CA17A4554,
    0x3D6E5CBD3D50FFFC, 0xBD6C69A65A23A170, 0xBD35B967F4471DFC, 0x3D6F4799F4F6543E,
    0xBD6B0B0DE3077D7E, 0xBD537B720E4A694B, 0x3D65AD1D904C1D4E, 0xBD600349CC67F9B2,
    0xBD697794F689F843, 0xBD3A342C2AF0003C, 0x3D5F1546AAA3361C, 0x3D50E35F73F7A018,
    0x3D630701CE63EAB9, 0xBD3A6976F5EB0963, 0x3D5D309C2CC91A85, 0xBD6D0B1C68651946,
    0xBD609EC17A426426, 0xBD3F4BD8DB0A7CC1, 0x3D4394A11B1C1EE4, 0x3D54AEC442BE1015,
    0xBD67FCB18ED9D603, 0x3D67E1B259D2F3DA, 0xBD6ED2A52C73BF78, 0x3D56FABA4CDD147D,
    0x3D584BF2B68D766F, 0x3D40931A909FEA5E, 0x3D4EC5197DDB55D3, 0x3D5B7BF7861D37AC,
    0x3D5A21AC25DB1EF3, 0xBD542A9E21373414, 0xBD6DAFA08CECADB1, 0x3D3E1F8DF68DBCF3,
    0x3D3BB2CD720EC44C, 0xBD49C24CA098362B, 0x3D60FEC69C695D7F, 0x3D6F404E57963891,
    0xBD657D49676844CC, 0x3D592DFBC7D93617, 0x3D65E9A98F33A396, 0x3D52DD98B97BAEF0,
    0x3D1A07BD8B34BE7C, 0xBD17AFA4392F1BA7, 0xBD5DCA290F818480, 0x3D5D1772F5386374,
    0x3D60BE1FB590A1F5, 0xBD6E2CE9146D271A, 0xBD65E6563BBD9FC9, 0x3D66FAA404263D0B,
    0xBD5AA33736867A17, 0x3D6EC27D0B7B37B3, 0xBD244FDD840B8591, 0x3D6BB09CB0985646,
    0x3D46ABB9DF22BC57, 0xBD58CD7DC73BD194, 0x3D6F2CFB29AAA5F0, 0x3D66757006095FD2,
];

#[inline]
fn f(bits: u64) -> f64 {
    f64::from_bits(bits)
}

/// 2^n for a normal power, -1022 <= n <= 1023.
#[inline]
fn pow2(n: i32) -> f64 {
    debug_assert!((-1022..=1023).contains(&n));
    f64::from_bits(((n + 1023) as u64) << 52)
}

/// `_mm512_scalef_pd(a, b)` for a finite `a` and b = n, an integer: a * 2^n, rounded once
/// (to nearest, even), also when the result is subnormal or overflows. Below 2^-1022 the
/// scaling is split as musl's `scalbn` splits it, so that only the last product rounds.
#[inline]
fn scalef(a: f64, mut n: i32) -> f64 {
    let mut y = a;
    if n > 1023 {
        y *= pow2(1023);
        n -= 1023;
        if n > 1023 {
            y *= pow2(1023);
            n -= 1023;
            if n > 1023 {
                n = 1023;
            }
        }
    } else if n < -1022 {
        // 2^-1022 * 2^53: exact while y stays normal; then n >= -1022 - 53 keeps the last
        // product's single rounding the only one
        y *= pow2(-969);
        n += 969;
        if n < -1022 {
            y *= pow2(-969);
            n += 969;
            if n < -1022 {
                n = -1022;
            }
        }
    }
    y * pow2(n)
}

/// numpy 1.21.6's float64 `np.exp` on an AVX512F CPU: one lane of `AVX512F_exp_DOUBLE`.
///
/// NaN gives NaN (`NPY_NAN`, whatever the input's sign and payload); x > 0x1.62e42fefa39efp+9
/// (+inf included) gives +inf; x < -0x1.74910d52d3053p+9 (-inf included) gives +0; |x| < 2^-54
/// gives 1. Otherwise Tang's table-driven method: x = (32m + j) ln2/32 + r, exp(x) =
/// 2^m (2^(j/32) + 2^(j/32) p(r)).
pub fn np_exp(x: f64) -> f64 {
    // the special lanes (nan_mask, xmax_mask, xmin_mask, nearzero_mask), in the order the
    // blends apply them; they do not overlap
    if x.is_nan() {
        return f(NAN_BITS);
    }
    if x > f(EXP_TH_MAX) {
        return f64::INFINITY;
    }
    if x < f(EXP_TH_MIN) {
        return 0.0;
    }
    if x.abs() < f(EXP_TH_NEARZERO) {
        // _mm512_add_pd(x, ones_d) with x already zeroed in these lanes
        return 0.0 + 1.0;
    }

    // z = x * 32/ln2
    let z = x * f(INV_LN2_MUL_32);
    // round to nearest
    let kd = z + f(RINT_CVT_MAGIC);
    let ki = kd.to_bits();
    let kd = kd - f(RINT_CVT_MAGIC);

    // r = (x + kd*mNegL1) + kd*mNegL2
    let r1 = kd.mul_add(f(TANG_NEG_L1), x);
    let r2 = kd * f(TANG_NEG_L2);
    let r = r1 + r2;

    // polynomial approximation for exp(r) - 1
    let mut q = f(TANG_A5).mul_add(r, f(TANG_A4));
    q = q.mul_add(r, f(TANG_A3));
    q = q.mul_add(r, f(TANG_A2));
    q = q.mul_add(r, f(TANG_A1));
    q *= r;
    let mut p = r.mul_add(q, r2);
    p = r1 + p;

    // 2^(j/32) from the table
    let j = (ki & 0x1f) as usize;
    let top = f(EXP_TABLE_TOP[j]);
    let tail = f(EXP_TABLE_TAIL[j]);

    // s = top + tail; exp(x) = 2^m * (top + (tail + s * p))
    let s = top + tail;
    let mut res = s.mul_add(p, tail);
    res += top;
    // _mm512_scalef_pd(res, kd / 32): scaled by 2^floor(kd / 32)
    scalef(res, (kd / 32.0).floor() as i32)
}

/// numpy 1.21.6's float64 `np.log` on an AVX512F CPU: one lane of `AVX512F_log_DOUBLE`.
///
/// x in (1 - 2^-4, 1 + 0x1.09p-4) goes to the C library's `log` (glibc 2.27 in the image,
/// correctly rounded: [`log_near1`]). Otherwise: NaN gives NaN (`NPY_NAN`, positive); x < 0
/// (-inf included) gives -NaN; ±0 gives -inf; +inf gives +inf. Subnormal x is normalised. Then
/// Tang's table-driven method: x = 2^k z, z in [1, 2), c = 1 + i/64 from z's first six bits,
/// log(x) = k ln2 + log(c) + log(z/c), log(z/c) = u + u v (A1 + v (A2 + v (A3 + v A4))),
/// u = 2 (z - c) / (z + c), v = u^2.
pub fn np_log(x: f64) -> f64 {
    // call glibc when x on (1.0 - 0x1p-4, 1.0 + 0x1.09p-4)
    if x < LOG_TO_GLIBC_MAX && x > LOG_TO_GLIBC_MIN {
        return log_near1(x);
    }
    // the special lanes, in the order the blends apply them (later ones win; none overlap)
    if x.is_nan() {
        return f(NAN_BITS);
    }
    if x < 0.0 {
        return f(NEG_NAN_BITS);
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x == f64::INFINITY {
        return f64::INFINITY;
    }

    let mut ix = x.to_bits() as i64;
    // normalize x when it is denormal
    if (ix as u64) & 0xfff0000000000000 == 0 {
        ix = (x * f(0x4330000000000000)).to_bits() as i64; // x * 0x1p52
        ix = ix.wrapping_sub(52i64 << 52);
    }

    // x = 2^k * z; z in [1, 2)
    let tmp = ix.wrapping_sub(0x3ff0000000000000);
    let i = (tmp >> (52 - 6)) & 0x3f;
    let ik = tmp >> 52;
    let z = f64::from_bits(ix.wrapping_sub(tmp & (0xfff0000000000000u64 as i64)) as u64);
    // c = i/64 + 1
    let c = (i as i32 as f64).mul_add(f(LOG_INV64), 1.0);

    // u = 2 * (z - c) / (z + c)
    let mut u = (z - c) / (z + c);
    u *= 2.0;
    // v = u * u
    let v = u * u;

    // log(z/c) = u + u*v*(A1 + v*(A2 + v*(A3 + v*A4)))
    let mut res = v.mul_add(f(TANG_LOG_A4), f(TANG_LOG_A3));
    res = v.mul_add(res, f(TANG_LOG_A2));
    res = v.mul_add(res, f(TANG_LOG_A1));
    res *= v;
    res = u.mul_add(res, u);

    // the table
    let c_hi = f(LOG_TABLE_TOP[i as usize]);
    let c_lo = f(LOG_TABLE_TAIL[i as usize]);

    // log(x) = k * ln2_hi + c_hi + k * ln2_lo + c_lo + log(z/c)
    let k = ik as i32 as f64;
    let mut tt = k.mul_add(f(TANG_LOG_LN2HI), c_hi);
    let tt2 = k.mul_add(f(TANG_LOG_LN2LO), c_lo);
    tt += tt2;
    tt + res
}

// ---- the correctly rounded log near 1 (glibc 2.27's `log` there) ---------------------------

/// The correctly rounded (to nearest) natural log of x, for 0.5 <= x <= 2; as glibc 2.27's
/// `log` returns it. `np_log` calls it for x in (1 - 2^-4, 1 + 0x1.09p-4).
///
/// r = x - 1 is exact (Sterbenz). log(1 + r) = r S, S = sum_{k>=1} (-r)^(k-1) / k, is first
/// summed in double-double; if the result, give or take a generous bound on its error
/// (2^-90 relative, against an error below about 2^-100), rounds to one double (Ziv's test),
/// that is the answer. Otherwise S is summed again in 256-bit fixed point and rounded exactly.
pub fn log_near1(x: f64) -> f64 {
    debug_assert!((0.5..=2.0).contains(&x));
    let r = x - 1.0;
    if r == 0.0 {
        return 0.0;
    }
    let (hi, lo) = log1p_dd(r);
    let e = hi.abs() * f(0x3A50000000000000); // 2^-90
    let a = hi + (lo - e);
    let b = hi + (lo + e);
    if a == b {
        return a;
    }
    log1p_mp(r)
}

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    let e = (a - (s - bb)) + (b - bb);
    (s, e)
}

#[inline]
fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}

/// (h, l) * d, double-double times double
#[inline]
fn dd_mul_d(h: f64, l: f64, d: f64) -> (f64, f64) {
    let p = h * d;
    let e = h.mul_add(d, -p);
    fast_two_sum(p, l.mul_add(d, e))
}

/// (ah, al) + (bh, bl)
#[inline]
fn dd_add(ah: f64, al: f64, bh: f64, bl: f64) -> (f64, f64) {
    let (s, e) = two_sum(ah, bh);
    let (t, f) = two_sum(al, bl);
    let (s, e) = fast_two_sum(s, e + t);
    fast_two_sum(s, e + f)
}

/// log(1 + r) in double-double, |r| <= 0.0647: Horner's rule over the series's first 28 terms.
fn log1p_dd(r: f64) -> (f64, f64) {
    const N: i32 = 28;
    // (-1)^(k+1) / k in double-double
    let coef = |k: i32| -> (f64, f64) {
        let kf = k as f64;
        let h = 1.0 / kf;
        let l = (-h).mul_add(kf, 1.0) / kf;
        if k % 2 == 0 {
            (-h, -l)
        } else {
            (h, l)
        }
    };
    let (mut ph, mut pl) = coef(N);
    for k in (1..N).rev() {
        let (mh, ml) = dd_mul_d(ph, pl, r);
        let (ch, cl) = coef(k);
        let s = dd_add(mh, ml, ch, cl);
        ph = s.0;
        pl = s.1;
    }
    dd_mul_d(ph, pl, r)
}

/// Unsigned fixed point with 250 fractional bits in four 64-bit limbs, least significant first.
type Fx = [u64; 4];
const FX_FRAC: u32 = 250;

fn fx_add(a: &Fx, b: &Fx) -> Fx {
    let mut out = [0u64; 4];
    let mut carry = 0u128;
    for i in 0..4 {
        let s = a[i] as u128 + b[i] as u128 + carry;
        out[i] = s as u64;
        carry = s >> 64;
    }
    out
}

fn fx_sub(a: &Fx, b: &Fx) -> Fx {
    let mut out = [0u64; 4];
    let mut borrow = 0i128;
    for i in 0..4 {
        let d = a[i] as i128 - b[i] as i128 - borrow;
        if d < 0 {
            out[i] = (d + (1i128 << 64)) as u64;
            borrow = 1;
        } else {
            out[i] = d as u64;
            borrow = 0;
        }
    }
    out
}

/// a * m as a five-limb integer
fn fx_mul_small(a: &Fx, m: u64) -> [u64; 5] {
    let mut out = [0u64; 5];
    let mut carry = 0u128;
    for i in 0..4 {
        let p = a[i] as u128 * m as u128 + carry;
        out[i] = p as u64;
        carry = p >> 64;
    }
    out[4] = carry as u64;
    out
}

/// a >> s (truncating), s < 256, into four limbs (the caller knows the result fits)
fn shr5(a: &[u64; 5], s: u32) -> Fx {
    let (w, b) = ((s / 64) as usize, s % 64);
    let mut out = [0u64; 4];
    for (i, o) in out.iter_mut().enumerate() {
        let lo = if i + w < 5 { a[i + w] } else { 0 };
        let hi = if i + w + 1 < 5 { a[i + w + 1] } else { 0 };
        *o = if b == 0 { lo } else { (lo >> b) | (hi << (64 - b)) };
    }
    out
}

fn fx_div_small(a: &Fx, d: u64) -> Fx {
    let mut out = [0u64; 4];
    let mut rem = 0u128;
    for i in (0..4).rev() {
        let cur = (rem << 64) | a[i] as u128;
        out[i] = (cur / d as u128) as u64;
        rem = cur % d as u128;
    }
    out
}

/// log(1 + r), correctly rounded, for 0 < |r| <= 1/2 with r a double: S in 250-bit fixed point
/// (each term truncated, so S is within about 2^-243 of its value), then r S rounded once.
fn log1p_mp(r: f64) -> f64 {
    // |r| = m 2^e, m < 2^53 an integer
    let bits = r.abs().to_bits();
    let (m, e) = {
        let exp = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        if exp == 0 {
            (frac, -1074)
        } else {
            (frac | (1u64 << 52), exp - 1075)
        }
    };
    debug_assert!(e <= -54);
    let shift = (-e) as u32; // the product p * m is shifted right by -e
    // the terms |r|^(k-1)/k: all add when r < 0; they alternate when r > 0
    let mut pow: Fx = [0, 0, 0, 1u64 << (FX_FRAC - 192)]; // 1
    let mut pos: Fx = [0; 4];
    let mut neg: Fx = [0; 4];
    let mut k = 1u64;
    while pow != [0u64; 4] {
        let term = fx_div_small(&pow, k);
        if r < 0.0 || k % 2 == 1 {
            pos = fx_add(&pos, &term);
        } else {
            neg = fx_add(&neg, &term);
        }
        pow = if shift < 256 + 64 { shr5(&fx_mul_small(&pow, m), shift) } else { [0; 4] };
        k += 1;
    }
    let s = fx_sub(&pos, &neg); // S, about 1

    // |log(1 + r)| = m * s * 2^(e - 250): round the integer m * s (up to 309 bits) to 53 bits
    let prod = fx_mul_small(&s, m);
    let mut top = 0i32; // the index of its highest set bit
    for i in (0..5).rev() {
        if prod[i] != 0 {
            top = 64 * i as i32 + 63 - prod[i].leading_zeros() as i32;
            break;
        }
    }
    let drop = (top - 52) as u32; // bits below the 53 kept (top is far above 52)
    let bit = |n: u32| -> u64 { (prod[(n / 64) as usize] >> (n % 64)) & 1 };
    let mut mant = 0u64;
    for n in (drop..=top as u32).rev() {
        mant = (mant << 1) | bit(n);
    }
    let half = bit(drop - 1) == 1;
    let sticky = (0..drop - 1).any(|n| bit(n) == 1);
    if half && (sticky || mant & 1 == 1) {
        mant += 1; // 2^53 at most, still exact as a double
    }
    let mag = scalef(mant as f64, drop as i32 + e - FX_FRAC as i32);
    if r < 0.0 {
        -mag
    } else {
        mag
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The double-double route, wherever Ziv's test lets it answer, agrees with the 256-bit one,
    /// and seldom fails to answer on x spread over the range. (x = 1 + r with r a few ulps of 1
    /// gives log(x) = r - r^2/2 + ..., within about r^3 of a double or a midpoint: those are the
    /// hard cases, which the 256-bit route decides.)
    #[test]
    fn near1_routes_agree() {
        let mut s = 0x9E3779B97F4A7C15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        let mut undecided = 0;
        for n in 0..20_000 {
            let u = (next() >> 11) as f64 / (1u64 << 53) as f64;
            let x = if n % 2 == 0 {
                LOG_TO_GLIBC_MIN + u * (LOG_TO_GLIBC_MAX - LOG_TO_GLIBC_MIN)
            } else {
                // close to 1: r = ±2^-(5..53) scaled
                let e = 5 + (next() % 49) as i32;
                1.0 + (u - 0.5) * 2.0 * pow2(-e)
            };
            let r = x - 1.0;
            if r == 0.0 {
                continue;
            }
            let (hi, lo) = log1p_dd(r);
            let e = hi.abs() * f(0x3A50000000000000);
            let (a, b) = (hi + (lo - e), hi + (lo + e));
            let mp = log1p_mp(r);
            if a == b {
                assert_eq!(a.to_bits(), mp.to_bits(), "x = {x:e}");
            } else if n % 2 == 0 {
                undecided += 1;
            }
            assert_eq!(log_near1(x).to_bits(), mp.to_bits());
        }
        assert!(undecided < 5, "{undecided}");
    }

    #[test]
    fn scalef_rounds_once() {
        // 1.5 * 2^-1074 is a tie: to even, 2^-1073; 1.75 * 2^-1075 rounds up to 2^-1074
        assert_eq!(scalef(1.5, -1074).to_bits(), 2);
        assert_eq!(scalef(1.75, -1075).to_bits(), 1);
        assert_eq!(scalef(1.25, -1075).to_bits(), 1);
        assert_eq!(scalef(0.75, 1024), 0.75 * 2f64.powi(1023) * 2.0);
        assert_eq!(scalef(1.0, -1022), f64::MIN_POSITIVE);
    }
}
