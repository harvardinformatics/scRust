//! R's collation of strings, as `sort()`, `order()` and `factor()` use it on a character vector
//! (R 4.5.3's `Scollate` in `src/main/util.c`; milestone M42, docs/PLAN.md G7).
//!
//! R built with ICU (`capabilities("ICU")`, as the workflow's R env is) compares strings with an ICU
//! collator, unless `LC_ALL` (or, unset, `LC_COLLATE`) is `C` or the collation locale is `C`, when it
//! uses `strcmp`. On its first comparison R sets ICU's default locale to the session's `LC_COLLATE`
//! (`uloc_setDefault(getLocale())`, e.g. `en_US.UTF-8`) and opens the default collator
//! (`ucol_open(NULL)`; for `en_US` ICU's root rules, which `icuGetCollate("actual")` reports as
//! `"root"`), then compares the strings' UTF-8 with `ucol_strcollIter`. [`Collator::icu`] does the
//! same with ICU 78.3, the R env's exact build (`envs/rust-dev.yml`), through `ucol_strcollUTF8`,
//! which compares as the UTF-8 iterators do. M41 found the workflow's jobs ran under `en_US.UTF-8`.
//!
//! R's orders are total: `order()` and `sort.list()` break equal collation keys by position
//! (`listgreater`, `orderVector1`), and `factor()` orders the unique values with `order()`. So
//! [`order`] sorts by (the collator's comparison, position), which every correct sort gives alike.

use std::cmp::Ordering;
use std::ffi::CString;
use std::os::raw::{c_char, c_int, c_void};

type UErrorCode = c_int;

extern "C" {
    fn uloc_setDefault_78(locale_id: *const c_char, status: *mut UErrorCode);
    fn ucol_open_78(loc: *const c_char, status: *mut UErrorCode) -> *mut c_void;
    fn ucol_close_78(coll: *mut c_void);
    fn ucol_strcollUTF8_78(
        coll: *const c_void,
        source: *const c_char,
        source_length: i32,
        target: *const c_char,
        target_length: i32,
        status: *mut UErrorCode,
    ) -> c_int;
    fn ucol_getLocaleByType_78(coll: *const c_void, kind: c_int, status: *mut UErrorCode) -> *const c_char;
}

/// ICU's `U_FAILURE`: error codes are positive (warnings are negative).
fn failed(status: UErrorCode) -> bool {
    status > 0
}

/// How R compares two strings in a session.
pub enum Collator {
    /// `strcmp`: byte order, as R under `LC_COLLATE=C`.
    Bytes,
    /// An ICU collator, as R under any other collation locale.
    Icu(*mut c_void),
}

// ICU documents its comparison functions (ucol_strcollUTF8) as safe on a const collator shared between
// threads; the collator is opened once and only compared with.
unsafe impl Send for Collator {}
unsafe impl Sync for Collator {}

impl Drop for Collator {
    fn drop(&mut self) {
        if let Collator::Icu(c) = *self {
            // SAFETY: c came from ucol_open and is closed once.
            unsafe { ucol_close_78(c) }
        }
    }
}

impl Collator {
    /// R's collator for a session whose `LC_COLLATE` is `locale` (the workflow's: `en_US.UTF-8`):
    /// byte order for `C` or `POSIX`, otherwise ICU with `locale` as its default locale.
    pub fn for_locale(locale: &str) -> Result<Collator, String> {
        if locale == "C" || locale == "POSIX" {
            return Ok(Collator::Bytes);
        }
        Collator::icu(locale)
    }

    /// `uloc_setDefault(locale)` and `ucol_open(NULL)`, as R's `Scollate` opens its collator. This
    /// sets ICU's process-wide default locale.
    pub fn icu(locale: &str) -> Result<Collator, String> {
        let loc = CString::new(locale).map_err(|e| e.to_string())?;
        let mut status: UErrorCode = 0;
        // SAFETY: a NUL-terminated string and a valid status pointer.
        unsafe { uloc_setDefault_78(loc.as_ptr(), &mut status) };
        if failed(status) {
            return Err(format!("failed to set ICU locale ({status})"));
        }
        // SAFETY: a null locale (the default) and a valid status pointer.
        let c = unsafe { ucol_open_78(std::ptr::null(), &mut status) };
        if failed(status) || c.is_null() {
            return Err(format!("failed to open ICU collator ({status})"));
        }
        Ok(Collator::Icu(c))
    }

    /// The locale whose rules the collator uses (`ucol_getLocaleByType(ULOC_ACTUAL_LOCALE)`, what R's
    /// `icuGetCollate("actual")` reports); `"C"` for byte order.
    pub fn actual_locale(&self) -> String {
        match *self {
            Collator::Bytes => "C".to_string(),
            Collator::Icu(c) => {
                let mut status: UErrorCode = 0;
                // SAFETY: a valid collator; ULOC_ACTUAL_LOCALE is 0.
                let p = unsafe { ucol_getLocaleByType_78(c, 0, &mut status) };
                if failed(status) || p.is_null() {
                    return String::new();
                }
                // SAFETY: ICU returns a NUL-terminated string it owns.
                unsafe { std::ffi::CStr::from_ptr(p) }.to_string_lossy().into_owned()
            }
        }
    }

    /// `Scollate(a, b)`: the sign of the comparison of two strings.
    pub fn compare(&self, a: &str, b: &str) -> Ordering {
        if a == b {
            return Ordering::Equal; // scmp's identical-string shortcut
        }
        match *self {
            Collator::Bytes => a.as_bytes().cmp(b.as_bytes()),
            Collator::Icu(c) => {
                let mut status: UErrorCode = 0;
                // SAFETY: a valid collator and two UTF-8 buffers with their lengths.
                let r = unsafe {
                    ucol_strcollUTF8_78(
                        c,
                        a.as_ptr() as *const c_char,
                        a.len() as i32,
                        b.as_ptr() as *const c_char,
                        b.len() as i32,
                        &mut status,
                    )
                };
                assert!(!failed(status), "could not collate using ICU ({status})");
                r.cmp(&0)
            }
        }
    }

    /// `order(x)` of a character vector (0-based): by the collation, then by position.
    pub fn order<S: AsRef<str>>(&self, x: &[S]) -> Vec<usize> {
        let mut idx: Vec<usize> = (0..x.len()).collect();
        idx.sort_by(|&i, &j| self.compare(x[i].as_ref(), x[j].as_ref()).then(i.cmp(&j)));
        idx
    }

    /// `levels(factor(x))`: the unique values in collation order (R's `factor()` orders
    /// `unique(x)` with `order()`).
    pub fn factor_levels<S: AsRef<str>>(&self, x: &[S]) -> Vec<String> {
        let mut seen = std::collections::HashSet::new();
        let uniq: Vec<&str> = x.iter().map(|s| s.as_ref()).filter(|s| seen.insert(*s)).collect();
        self.order(&uniq).into_iter().map(|i| uniq[i].to_string()).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The order R 4.5.3 gave these names in the workflow's env (`LC_COLLATE` en_US.UTF-8, ICU 78.3:
    /// `sort(x)`), and under C.
    #[test]
    fn r_sort_of_gene_like_names() {
        let x = ["a_b", "a-b", "ab", "A1", "a1", "Gapdh", "gapdh", "GAPDH", "mt.Nd1", "mt-Nd1", "_x", "x"];
        let icu = Collator::for_locale("en_US.UTF-8").unwrap();
        assert_eq!(icu.actual_locale(), "root");
        let got: Vec<&str> = icu.order(&x).into_iter().map(|i| x[i]).collect();
        assert_eq!(got, ["_x", "a_b", "a-b", "a1", "A1", "ab", "gapdh", "Gapdh", "GAPDH", "mt-Nd1", "mt.Nd1", "x"]);
        let c = Collator::for_locale("C").unwrap();
        let got: Vec<&str> = c.order(&x).into_iter().map(|i| x[i]).collect();
        assert_eq!(got, ["A1", "GAPDH", "Gapdh", "_x", "a-b", "a1", "a_b", "ab", "gapdh", "mt-Nd1", "mt.Nd1", "x"]);
    }
}
