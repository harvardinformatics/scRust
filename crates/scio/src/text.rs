//! Numbers as text, exactly as the R reference scripts write them (`fmt17` in
//! `validation/R/lib/io.R`): C's `printf("%.17g")`, which glibc rounds correctly, so 17
//! significant digits identify every double and Rust's correctly rounded parser gives back the
//! same bits. Integer-valued doubles come out as integers; trailing zeros are dropped.

/// R's `NA_real_` test (a NaN whose low word is 1954).
pub fn is_na(x: f64) -> bool {
    x.is_nan() && (x.to_bits() & 0xffff_ffff) == 1954
}

/// C's `%.{p}g` for a finite double, p >= 1: scientific notation when the decimal exponent X of
/// the value rounded to p digits is below -4 or at least p, fixed otherwise; trailing zeros
/// (and a bare decimal point) removed; the exponent has at least two digits.
pub fn fmt_g(x: f64, p: usize) -> String {
    let mut out = Vec::with_capacity(p + 8);
    push_g(&mut out, x, p);
    String::from_utf8(out).unwrap()
}

/// [`fmt_g`] appended to `out`, without allocating (p <= 300). The `%e` conversion of the
/// value rounded to p significant digits (Rust's float formatting is exact, as glibc's) gives
/// the digits and X; the fixed conversion `%.{p-1-X}f` rounds at the same decimal place, so it
/// has the same digits, and only the decimal point moves.
pub fn push_g(out: &mut Vec<u8>, x: f64, p: usize) {
    use std::io::Write as _;
    debug_assert!(x.is_finite() && (1..=300).contains(&p));
    if x.is_sign_negative() {
        out.push(b'-'); // a negative zero too, as C writes it
    }
    let mut buf = [0u8; 320];
    let used = {
        let mut w = &mut buf[..];
        write!(w, "{:.*e}", p - 1, x.abs()).expect("the precision fits the buffer");
        320 - w.len()
    };
    let e = &buf[..used];
    let epos = e.iter().position(|&c| c == b'e').unwrap();
    let (mant, exp) = (&e[..epos], &e[epos + 1..]);
    let (neg_exp, exp_digits) = match exp.split_first() {
        Some((b'-', rest)) => (true, rest),
        _ => (false, exp),
    };
    let xexp_abs = exp_digits.iter().fold(0i32, |v, &c| v * 10 + (c - b'0') as i32);
    let xexp = if neg_exp { -xexp_abs } else { xexp_abs };
    // the p digits without the point ("d.ddd" or "d"), and how many remain once trailing zeros go
    let mut digits = [0u8; 320];
    digits[0] = mant[0];
    let rest = mant.get(2..).unwrap_or(&[]);
    digits[1..1 + rest.len()].copy_from_slice(rest);
    let mut keep = 1 + rest.len();
    while keep > 1 && digits[keep - 1] == b'0' {
        keep -= 1;
    }
    if xexp < -4 || xexp >= p as i32 {
        out.push(digits[0]);
        if keep > 1 {
            out.push(b'.');
            out.extend_from_slice(&digits[1..keep]);
        }
        out.push(b'e');
        out.push(if neg_exp { b'-' } else { b'+' });
        if xexp_abs < 10 {
            out.push(b'0');
        }
        out.extend_from_slice(exp_digits);
    } else if xexp >= 0 {
        let int = xexp as usize + 1; // at most p digits before the point
        out.extend_from_slice(&digits[..int]);
        if keep > int {
            out.push(b'.');
            out.extend_from_slice(&digits[int..keep]);
        }
    } else {
        out.extend_from_slice(b"0.");
        for _ in 0..(-xexp - 1) {
            out.push(b'0');
        }
        out.extend_from_slice(&digits[..keep]);
    }
}

/// `fmt17(x)`: `%.17g`, with R's spellings `NA`, `NaN`, `Inf` and `-Inf`.
pub fn fmt17(x: f64) -> String {
    if is_na(x) {
        "NA".into()
    } else if x.is_nan() {
        "NaN".into()
    } else if x == f64::INFINITY {
        "Inf".into()
    } else if x == f64::NEG_INFINITY {
        "-Inf".into()
    } else {
        fmt_g(x, 17)
    }
}

/// [`fmt17`] of a finite value, appended to `out` without allocating.
pub fn push17(out: &mut Vec<u8>, x: f64) {
    push_g(out, x, 17)
}

/// Parses what [`fmt17`] writes back into the exact double (`NA` becomes R's `NA_real_`).
pub fn parse17(s: &str) -> Option<f64> {
    match s {
        "NA" => Some(f64::from_bits(0x7ff0_0000_0000_07a2)),
        "NaN" => Some(f64::from_bits(0x7ff8_0000_0000_0000)),
        "Inf" => Some(f64::INFINITY),
        "-Inf" => Some(f64::NEG_INFINITY),
        _ => s.parse().ok(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The string-based `%.{p}g` that [`push_g`] replaced in M40, kept to check it: the fixed
    /// conversion formatted on its own.
    fn fmt_g_strings(x: f64, p: usize) -> String {
        debug_assert!(x.is_finite() && p >= 1);
        // the %e conversion decides the exponent (Rust's float formatting is exact, as glibc's)
        let e = format!("{:.*e}", p - 1, x);
        let (mant, exp) = e.split_once('e').unwrap();
        let xexp: i32 = exp.parse().unwrap();
        let s = if xexp < -4 || xexp >= p as i32 {
            let mant = strip_zeros(mant);
            format!("{mant}e{}{:02}", if xexp < 0 { '-' } else { '+' }, xexp.abs())
        } else {
            strip_zeros(&format!("{:.*}", (p as i32 - 1 - xexp) as usize, x)).to_string()
        };
        if x == 0.0 && x.is_sign_negative() && !s.starts_with('-') {
            format!("-{s}")
        } else {
            s
        }
    }

    fn strip_zeros(s: &str) -> &str {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.')
        } else {
            s
        }
    }

    #[test]
    fn familiar_values() {
        for (x, s) in [
            (0.0, "0"),
            (-0.0, "-0"),
            (1.0, "1"),
            (24.0, "24"),
            (0.25, "0.25"),
            (0.29, "0.28999999999999998"),
            (0.2413793103448276, "0.2413793103448276"),
            (1e-5, "1.0000000000000001e-05"),
            (0.0001, "0.0001"),
            (1e17, "1e+17"),
            (123456789012345678.0, "1.2345678901234568e+17"),
            (12345678901234567.0, "12345678901234568"),
            (202.115_264_261_982_8, "202.11526426198279"),
            (f64::INFINITY, "Inf"),
            (f64::from_bits(0x7ff0_0000_0000_07a2), "NA"),
        ] {
            assert_eq!(fmt17(x), s, "{x:e}");
            assert_eq!(parse17(s).unwrap().to_bits(), x.to_bits(), "{s}");
        }
    }

    /// `%.17g` against glibc's printf, which R calls.
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    #[test]
    fn matches_glibc_printf() {
        use std::ffi::{c_char, c_int, CStr, CString};
        extern "C" {
            fn snprintf(buf: *mut c_char, n: usize, fmt: *const c_char, ...) -> c_int;
        }
        let fmt = CString::new("%.*g").unwrap();
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        for i in 0..300_000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let x = match i % 3 {
                0 => f64::from_bits(state),
                1 => (state >> 11) as f64 / (1u64 << 53) as f64,
                _ => ((state % 100_000) as f64) / [1.0, 7.0, 64.0, 1000.0][(i / 3) % 4],
            };
            if !x.is_finite() {
                continue;
            }
            let p = [17, 15, 1, 6, 20][i % 5] as c_int;
            let mut buf = vec![0 as c_char; 512];
            // SAFETY: the buffer is large enough for %.20g and its size is passed.
            let c = unsafe {
                snprintf(buf.as_mut_ptr(), buf.len(), fmt.as_ptr(), p, x);
                CStr::from_ptr(buf.as_ptr()).to_string_lossy().into_owned()
            };
            assert_eq!(fmt_g(x, p as usize), c, "%.{p}g of {x:e}");
            assert_eq!(fmt_g_strings(x, p as usize), c, "%.{p}g of {x:e}");
        }
    }
}
