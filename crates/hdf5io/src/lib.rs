//! HDF5 reading and writing for scRust, through libhdf5's C API (docs/PLAN.md Part H, decision
//! H-3: link libhdf5; M48: through declarations of our own in [`ffi`], as ICU's in `rcollate`, so the
//! workspace keeps no crates.io dependency).
//!
//! What CellBender's files need, and no more:
//! - files, groups, and the names of a group's members;
//! - datasets of integers, floats and strings (fixed-length, or variable-length on reading), of any
//!   rank, with their shape, maximum shape, chunking and filters (shuffle, deflate);
//! - attributes: strings (scalar, or with a null dataspace, as PyTables writes an empty `TITLE`)
//!   and numbers.
//!
//! Reading converts to the requested type as HDF5 does (`H5Dread` with a native memory type), so a
//! file's `int32` counts read as `f64` exactly; [`Dataset::dtype`] tells what the file stores.
//!
//! libhdf5 is not assumed thread-safe: every call into it holds one global lock. HDF5's own error
//! printing is turned off; a failure returns an [`Error`] naming the operation and the object.

pub mod ffi;
pub mod tenx;

use ffi::*;
use std::cell::Cell;
use std::ffi::{CStr, CString};
use std::fmt;
use std::io;
use std::os::raw::{c_char, c_uint, c_void};
use std::path::Path;
use std::sync::{Mutex, MutexGuard, Once};

/// A failed HDF5 operation.
#[derive(Debug, Clone, PartialEq)]
pub struct Error(pub String);

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "hdf5: {}", self.0)
    }
}

impl std::error::Error for Error {}

impl From<Error> for io::Error {
    fn from(e: Error) -> io::Error {
        io::Error::new(io::ErrorKind::InvalidData, e)
    }
}

pub type Result<T> = std::result::Result<T, Error>;

fn err<T>(m: impl Into<String>) -> Result<T> {
    Err(Error(m.into()))
}

static LOCK: Mutex<()> = Mutex::new(());
static INIT: Once = Once::new();

thread_local! {
    /// How many [`Guard`]s this thread holds: the lock is re-entrant, so an object dropped while
    /// the lock is held (on an error path) can close itself.
    static DEPTH: Cell<u32> = const { Cell::new(0) };
    /// Whether HDF5's error printing is off for this thread: a thread-safe libhdf5 keeps the
    /// setting per thread.
    static QUIET: Cell<bool> = const { Cell::new(false) };
}

/// The global lock, held by the outermost guard of a thread.
struct Guard(#[allow(dead_code)] Option<MutexGuard<'static, ()>>);

impl Drop for Guard {
    fn drop(&mut self) {
        DEPTH.with(|d| d.set(d.get() - 1));
    }
}

/// Takes the global lock, initialising the library once and silencing its error printing once per
/// thread.
fn lock() -> Guard {
    let depth = DEPTH.with(|d| {
        let v = d.get();
        d.set(v + 1);
        v
    });
    if depth > 0 {
        return Guard(None);
    }
    let g = LOCK.lock().unwrap_or_else(|p| p.into_inner());
    INIT.call_once(|| unsafe {
        H5open();
    });
    if !QUIET.with(|q| q.replace(true)) {
        unsafe { H5Eset_auto2(H5E_DEFAULT, std::ptr::null(), std::ptr::null_mut()) };
    }
    Guard(Some(g))
}

/// libhdf5's version, (major, minor, release).
pub fn library_version() -> (u32, u32, u32) {
    let _g = lock();
    let (mut a, mut b, mut c) = (0, 0, 0);
    unsafe { H5get_libversion(&mut a, &mut b, &mut c) };
    (a, b, c)
}

fn cstr(s: &str) -> Result<CString> {
    CString::new(s).or_else(|_| err(format!("name {s:?} holds a NUL byte")))
}

/// An identifier closed when dropped. Used only while the lock is held.
struct Hid(hid_t, unsafe extern "C" fn(hid_t) -> herr_t);

impl Hid {
    fn new(id: hid_t, close: unsafe extern "C" fn(hid_t) -> herr_t, what: impl FnOnce() -> String) -> Result<Hid> {
        if id < 0 {
            err(what())
        } else {
            Ok(Hid(id, close))
        }
    }
}

impl Drop for Hid {
    fn drop(&mut self) {
        unsafe { (self.1)(self.0) };
    }
}

/// A Rust number type with its HDF5 native memory type.
pub trait H5Num: Copy + Default + 'static {
    fn native() -> hid_t;
}

macro_rules! h5num {
    ($t:ty, $g:ident) => {
        impl H5Num for $t {
            fn native() -> hid_t {
                unsafe { $g }
            }
        }
    };
}
h5num!(i8, H5T_NATIVE_INT8_g);
h5num!(u8, H5T_NATIVE_UINT8_g);
h5num!(i16, H5T_NATIVE_INT16_g);
h5num!(u16, H5T_NATIVE_UINT16_g);
h5num!(i32, H5T_NATIVE_INT32_g);
h5num!(u32, H5T_NATIVE_UINT32_g);
h5num!(i64, H5T_NATIVE_INT64_g);
h5num!(u64, H5T_NATIVE_UINT64_g);
h5num!(f32, H5T_NATIVE_FLOAT_g);
h5num!(f64, H5T_NATIVE_DOUBLE_g);

/// A string type's character set.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Cset {
    Ascii,
    Utf8,
}

/// A fixed-length string type's padding.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrPad {
    NullTerm,
    NullPad,
    SpacePad,
}

/// What a dataset or attribute stores.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Dtype {
    /// An integer of `size` bytes.
    Int { size: usize, signed: bool },
    /// A float of `size` bytes.
    Float { size: usize },
    /// A string: `size` bytes when fixed, `None` when variable-length.
    Str { size: Option<usize>, cset: Cset, pad: StrPad },
    /// Another class (its `H5T_class_t` value).
    Other(i32),
}

/// A fixed-length string type for writing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StrType {
    pub size: usize,
    pub cset: Cset,
    pub pad: StrPad,
}

/// How a dataset is stored.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Layout {
    /// The chunk's dimensions; `None` for contiguous storage.
    pub chunk: Option<Vec<u64>>,
    /// The maximum dimensions (`None` in an entry: unlimited); `None`: the dimensions themselves.
    pub maxdims: Option<Vec<Option<u64>>>,
    /// The shuffle filter (applied before deflate, as h5py and PyTables apply it).
    pub shuffle: bool,
    /// The deflate filter's level.
    pub deflate: Option<u32>,
}

impl Layout {
    pub fn contiguous() -> Layout {
        Layout::default()
    }
}

/// A filter in a dataset's pipeline: its id (1 deflate, 2 shuffle, ...) and client values.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Filter {
    pub id: i32,
    pub values: Vec<u32>,
}

/// What a group's member is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Group,
    Dataset,
    Other,
}

fn type_info(t: hid_t) -> Dtype {
    unsafe {
        match H5Tget_class(t) {
            H5T_INTEGER => Dtype::Int { size: H5Tget_size(t), signed: H5Tget_sign(t) == H5T_SGN_2 },
            H5T_FLOAT => Dtype::Float { size: H5Tget_size(t) },
            H5T_STRING => {
                let size = if H5Tis_variable_str(t) > 0 { None } else { Some(H5Tget_size(t)) };
                let cset = if H5Tget_cset(t) == H5T_CSET_UTF8 { Cset::Utf8 } else { Cset::Ascii };
                let pad = match H5Tget_strpad(t) {
                    H5T_STR_NULLPAD => StrPad::NullPad,
                    H5T_STR_SPACEPAD => StrPad::SpacePad,
                    _ => StrPad::NullTerm,
                };
                Dtype::Str { size, cset, pad }
            }
            c => Dtype::Other(c),
        }
    }
}

fn string_type(st: StrType) -> Result<Hid> {
    unsafe {
        let t = Hid::new(H5Tcopy(H5T_C_S1_g), H5Tclose, || "H5Tcopy".into())?;
        let pad = match st.pad {
            StrPad::NullTerm => H5T_STR_NULLTERM,
            StrPad::NullPad => H5T_STR_NULLPAD,
            StrPad::SpacePad => H5T_STR_SPACEPAD,
        };
        let cset = if st.cset == Cset::Utf8 { H5T_CSET_UTF8 } else { H5T_CSET_ASCII };
        if H5Tset_size(t.0, st.size.max(1)) < 0 || H5Tset_strpad(t.0, pad) < 0 || H5Tset_cset(t.0, cset) < 0 {
            return err(format!("string type of {} bytes", st.size));
        }
        Ok(t)
    }
}

/// Packs strings into fixed-length records of `size` bytes, padded with NUL (or spaces). A string
/// may fill its record: numpy's `S<n>` arrays, which h5py and PyTables write with the `NullTerm`
/// padding, store an `n`-byte string in `n` bytes without a NUL, and HDF5 reads it back whole.
fn pack_strings(v: &[String], st: StrType) -> Result<Vec<u8>> {
    let size = st.size.max(1);
    let fill = if st.pad == StrPad::SpacePad { b' ' } else { 0 };
    let mut buf = vec![fill; v.len() * size];
    for (k, s) in v.iter().enumerate() {
        let b = s.as_bytes();
        if b.len() > size {
            return err(format!("string {s:?} ({} bytes) does not fit a {size}-byte string type", b.len()));
        }
        buf[k * size..k * size + b.len()].copy_from_slice(b);
    }
    Ok(buf)
}

/// Unpacks fixed-length records: each string ends at its first NUL (spaces trimmed at the end for
/// space padding).
fn unpack_strings(buf: &[u8], size: usize, pad: StrPad) -> Result<Vec<String>> {
    let mut out = Vec::with_capacity(buf.len() / size.max(1));
    for rec in buf.chunks(size.max(1)) {
        let mut end = rec.iter().position(|&c| c == 0).unwrap_or(rec.len());
        if pad == StrPad::SpacePad {
            while end > 0 && rec[end - 1] == b' ' {
                end -= 1;
            }
        }
        match std::str::from_utf8(&rec[..end]) {
            Ok(s) => out.push(s.to_string()),
            Err(_) => return err(format!("a string is not UTF-8: {:?}", &rec[..end])),
        }
    }
    Ok(out)
}

fn space_dims(space: hid_t) -> (i32, Vec<u64>, Vec<u64>) {
    unsafe {
        let class = H5Sget_simple_extent_type(space);
        let n = H5Sget_simple_extent_ndims(space).max(0) as usize;
        let mut dims = vec![0u64; n];
        let mut maxd = vec![0u64; n];
        if n > 0 {
            H5Sget_simple_extent_dims(space, dims.as_mut_ptr(), maxd.as_mut_ptr());
        }
        (class, dims, maxd)
    }
}

fn n_elements(class: i32, dims: &[u64]) -> usize {
    if class == H5S_NULL {
        0
    } else {
        dims.iter().product::<u64>() as usize
    }
}

/// Reads a dataset's or attribute's strings, fixed or variable-length.
fn read_strings_with(t: hid_t, space: hid_t, what: &str, read: &dyn Fn(hid_t, *mut c_void) -> herr_t) -> Result<Vec<String>> {
    let (class, dims, _) = space_dims(space);
    let n = n_elements(class, &dims);
    match type_info(t) {
        Dtype::Str { size: Some(size), cset, pad } => {
            let mt = string_type(StrType { size, cset, pad })?;
            let mut buf = vec![0u8; n * size];
            if n > 0 && read(mt.0, buf.as_mut_ptr() as *mut c_void) < 0 {
                return err(format!("reading {what}"));
            }
            unpack_strings(&buf, size, pad)
        }
        Dtype::Str { size: None, cset, .. } => unsafe {
            let mt = Hid::new(H5Tcopy(H5T_C_S1_g), H5Tclose, || "H5Tcopy".into())?;
            H5Tset_size(mt.0, H5T_VARIABLE);
            H5Tset_cset(mt.0, if cset == Cset::Utf8 { H5T_CSET_UTF8 } else { H5T_CSET_ASCII });
            let mut ptrs: Vec<*mut c_char> = vec![std::ptr::null_mut(); n];
            if n > 0 && read(mt.0, ptrs.as_mut_ptr() as *mut c_void) < 0 {
                return err(format!("reading {what}"));
            }
            let mut out = Vec::with_capacity(n);
            let mut bad = false;
            for &p in &ptrs {
                if p.is_null() {
                    out.push(String::new());
                } else {
                    match CStr::from_ptr(p).to_str() {
                        Ok(s) => out.push(s.to_string()),
                        Err(_) => bad = true,
                    }
                }
            }
            if n > 0 {
                H5Treclaim(mt.0, space, H5P_DEFAULT, ptrs.as_mut_ptr() as *mut c_void);
            }
            if bad {
                return err(format!("{what}: a string is not UTF-8"));
            }
            Ok(out)
        },
        d => err(format!("{what} holds {d:?}, not strings")),
    }
}

/// Something that holds attributes and (for files and groups) members.
pub trait Object {
    #[doc(hidden)]
    fn hid(&self) -> hid_t;
    #[doc(hidden)]
    fn describe(&self) -> String;

    /// The names of the attributes, in name order.
    fn attr_names(&self) -> Result<Vec<String>> {
        let _g = lock();
        let dot = cstr(".")?;
        let mut out = Vec::new();
        for k in 0.. {
            let n = unsafe { H5Aget_name_by_idx(self.hid(), dot.as_ptr(), H5_INDEX_NAME, H5_ITER_INC, k as hsize_t, std::ptr::null_mut(), 0, H5P_DEFAULT) };
            if n < 0 {
                break;
            }
            let mut buf = vec![0u8; n as usize + 1];
            unsafe { H5Aget_name_by_idx(self.hid(), dot.as_ptr(), H5_INDEX_NAME, H5_ITER_INC, k as hsize_t, buf.as_mut_ptr() as *mut c_char, buf.len(), H5P_DEFAULT) };
            buf.pop();
            out.push(String::from_utf8_lossy(&buf).into_owned());
        }
        Ok(out)
    }

    fn has_attr(&self, name: &str) -> Result<bool> {
        let _g = lock();
        let c = cstr(name)?;
        Ok(unsafe { H5Aexists(self.hid(), c.as_ptr()) } > 0)
    }

    /// An attribute's type, and its dataspace (`None` for a null dataspace, `Some(vec![])` for a
    /// scalar).
    fn attr_info(&self, name: &str) -> Result<(Dtype, Option<Vec<u64>>)> {
        let _g = lock();
        let c = cstr(name)?;
        unsafe {
            let a = Hid::new(H5Aopen(self.hid(), c.as_ptr(), H5P_DEFAULT), H5Aclose, || format!("{}: no attribute {name}", self.describe()))?;
            let t = Hid::new(H5Aget_type(a.0), H5Tclose, || "H5Aget_type".into())?;
            let s = Hid::new(H5Aget_space(a.0), H5Sclose, || "H5Aget_space".into())?;
            let (class, dims, _) = space_dims(s.0);
            Ok((type_info(t.0), if class == H5S_NULL { None } else { Some(dims) }))
        }
    }

    /// A string attribute's values (one for a scalar, none for a null dataspace).
    fn attr_strings(&self, name: &str) -> Result<Vec<String>> {
        let _g = lock();
        let c = cstr(name)?;
        unsafe {
            let a = Hid::new(H5Aopen(self.hid(), c.as_ptr(), H5P_DEFAULT), H5Aclose, || format!("{}: no attribute {name}", self.describe()))?;
            let t = Hid::new(H5Aget_type(a.0), H5Tclose, || "H5Aget_type".into())?;
            let s = Hid::new(H5Aget_space(a.0), H5Sclose, || "H5Aget_space".into())?;
            let what = format!("{} attribute {name}", self.describe());
            read_strings_with(t.0, s.0, &what, &|mt, buf| H5Aread(a.0, mt, buf))
        }
    }

    /// A numeric attribute's values, converted to `T`.
    fn attr_num<T: H5Num>(&self, name: &str) -> Result<Vec<T>> {
        let _g = lock();
        let c = cstr(name)?;
        unsafe {
            let a = Hid::new(H5Aopen(self.hid(), c.as_ptr(), H5P_DEFAULT), H5Aclose, || format!("{}: no attribute {name}", self.describe()))?;
            let s = Hid::new(H5Aget_space(a.0), H5Sclose, || "H5Aget_space".into())?;
            let (class, dims, _) = space_dims(s.0);
            let n = if class == H5S_SCALAR { 1 } else { n_elements(class, &dims) };
            let mut v = vec![T::default(); n];
            if n > 0 && H5Aread(a.0, T::native(), v.as_mut_ptr() as *mut c_void) < 0 {
                return err(format!("{}: reading attribute {name}", self.describe()));
            }
            Ok(v)
        }
    }

    /// Writes a scalar string attribute as PyTables does: a `NullTerm` string type exactly as long
    /// as `value` (at least one byte), in the character set `cset`.
    fn write_attr_str(&self, name: &str, value: &str, cset: Cset) -> Result<()> {
        self.write_attr_str_typed(name, Some(value), StrType { size: value.len().max(1), cset, pad: StrPad::NullTerm })
    }

    /// Writes a string attribute of type `st`: a scalar holding `value`, or, with `value` `None`,
    /// a null dataspace (PyTables' empty `TITLE`: a one-byte type and no value).
    fn write_attr_str_typed(&self, name: &str, value: Option<&str>, st: StrType) -> Result<()> {
        let _g = lock();
        let c = cstr(name)?;
        let buf = match value {
            Some(v) => pack_strings(&[v.to_string()], st)?,
            None => Vec::new(),
        };
        unsafe {
            let t = string_type(st)?;
            let s = Hid::new(H5Screate(if value.is_some() { H5S_SCALAR } else { H5S_NULL }), H5Sclose, || "H5Screate".into())?;
            let a = Hid::new(H5Acreate2(self.hid(), c.as_ptr(), t.0, s.0, H5P_DEFAULT, H5P_DEFAULT), H5Aclose, || format!("{}: creating attribute {name}", self.describe()))?;
            if value.is_none() {
                return Ok(());
            }
            if H5Awrite(a.0, t.0, buf.as_ptr() as *const c_void) < 0 {
                return err(format!("{}: writing attribute {name}", self.describe()));
            }
            Ok(())
        }
    }

    /// Writes a numeric attribute: a scalar when `scalar`, else one dimension.
    fn write_attr_num<T: H5Num>(&self, name: &str, values: &[T], scalar: bool) -> Result<()> {
        let _g = lock();
        let c = cstr(name)?;
        if scalar && values.len() != 1 {
            return err(format!("{}: scalar attribute {name} given {} values", self.describe(), values.len()));
        }
        unsafe {
            let s = if scalar {
                Hid::new(H5Screate(H5S_SCALAR), H5Sclose, || "H5Screate".into())?
            } else {
                let d = [values.len() as hsize_t];
                Hid::new(H5Screate_simple(1, d.as_ptr(), d.as_ptr()), H5Sclose, || "H5Screate_simple".into())?
            };
            let a = Hid::new(H5Acreate2(self.hid(), c.as_ptr(), T::native(), s.0, H5P_DEFAULT, H5P_DEFAULT), H5Aclose, || format!("{}: creating attribute {name}", self.describe()))?;
            if H5Awrite(a.0, T::native(), values.as_ptr() as *const c_void) < 0 {
                return err(format!("{}: writing attribute {name}", self.describe()));
            }
            Ok(())
        }
    }
}

/// Files and groups: members, subgroups and datasets.
pub trait Container: Object + Sized {
    /// The members' names, in name order.
    fn members(&self) -> Result<Vec<String>> {
        let _g = lock();
        let dot = cstr(".")?;
        let mut info = H5G_info_t { storage_type: 0, nlinks: 0, max_corder: 0, mounted: false };
        if unsafe { H5Gget_info(self.hid(), &mut info) } < 0 {
            return err(format!("{}: H5Gget_info", self.describe()));
        }
        let mut out = Vec::with_capacity(info.nlinks as usize);
        for k in 0..info.nlinks {
            let n = unsafe { H5Lget_name_by_idx(self.hid(), dot.as_ptr(), H5_INDEX_NAME, H5_ITER_INC, k, std::ptr::null_mut(), 0, H5P_DEFAULT) };
            if n < 0 {
                return err(format!("{}: member {k}", self.describe()));
            }
            let mut buf = vec![0u8; n as usize + 1];
            unsafe { H5Lget_name_by_idx(self.hid(), dot.as_ptr(), H5_INDEX_NAME, H5_ITER_INC, k, buf.as_mut_ptr() as *mut c_char, buf.len(), H5P_DEFAULT) };
            buf.pop();
            out.push(String::from_utf8_lossy(&buf).into_owned());
        }
        Ok(out)
    }

    /// Whether a member (a path relative to this object) exists.
    fn exists(&self, path: &str) -> Result<bool> {
        let _g = lock();
        // H5Lexists fails, rather than returning false, when an intermediate group is missing
        let mut at = String::new();
        for part in path.split('/').filter(|p| !p.is_empty()) {
            if !at.is_empty() {
                at.push('/');
            }
            at.push_str(part);
            let c = cstr(&at)?;
            if unsafe { H5Lexists(self.hid(), c.as_ptr(), H5P_DEFAULT) } <= 0 {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// What the member at `path` is.
    fn kind(&self, path: &str) -> Result<Kind> {
        let _g = lock();
        let c = cstr(path)?;
        unsafe {
            let o = Hid::new(H5Oopen(self.hid(), c.as_ptr(), H5P_DEFAULT), H5Oclose, || format!("{}: no member {path}", self.describe()))?;
            Ok(match H5Iget_type(o.0) {
                H5I_GROUP => Kind::Group,
                H5I_DATASET => Kind::Dataset,
                _ => Kind::Other,
            })
        }
    }

    fn group(&self, path: &str) -> Result<Group> {
        let _g = lock();
        let c = cstr(path)?;
        let id = unsafe { H5Gopen2(self.hid(), c.as_ptr(), H5P_DEFAULT) };
        if id < 0 {
            return err(format!("{}: no group {path}", self.describe()));
        }
        Ok(Group { id, name: format!("{}/{path}", self.describe()) })
    }

    fn create_group(&self, path: &str) -> Result<Group> {
        let _g = lock();
        let c = cstr(path)?;
        let id = unsafe { H5Gcreate2(self.hid(), c.as_ptr(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) };
        if id < 0 {
            return err(format!("{}: creating group {path}", self.describe()));
        }
        Ok(Group { id, name: format!("{}/{path}", self.describe()) })
    }

    fn dataset(&self, path: &str) -> Result<Dataset> {
        let _g = lock();
        let c = cstr(path)?;
        let id = unsafe { H5Dopen2(self.hid(), c.as_ptr(), H5P_DEFAULT) };
        if id < 0 {
            return err(format!("{}: no dataset {path}", self.describe()));
        }
        Ok(Dataset { id, name: format!("{}/{path}", self.describe()) })
    }

    /// Writes a numeric dataset of shape `dims` (empty: a scalar) from `data` in row-major order.
    fn write<T: H5Num>(&self, path: &str, data: &[T], dims: &[u64], layout: &Layout) -> Result<Dataset> {
        let n: u64 = dims.iter().product();
        if n as usize != data.len() {
            return err(format!("{}: dataset {path} of shape {dims:?} given {} values", self.describe(), data.len()));
        }
        let _g = lock();
        let d = create_dataset(self.hid(), &self.describe(), path, T::native(), dims, layout)?;
        if !data.is_empty() && unsafe { H5Dwrite(d.id, T::native(), H5S_ALL, H5S_ALL, H5P_DEFAULT, data.as_ptr() as *const c_void) } < 0 {
            return err(format!("{}: writing {path}", self.describe()));
        }
        Ok(d)
    }

    /// Writes a dataset of fixed-length strings of shape `dims`.
    fn write_strings(&self, path: &str, data: &[String], st: StrType, dims: &[u64], layout: &Layout) -> Result<Dataset> {
        let n: u64 = dims.iter().product();
        if n as usize != data.len() {
            return err(format!("{}: dataset {path} of shape {dims:?} given {} strings", self.describe(), data.len()));
        }
        let buf = pack_strings(data, st)?;
        let _g = lock();
        let t = string_type(st)?;
        let d = create_dataset(self.hid(), &self.describe(), path, t.0, dims, layout)?;
        if !data.is_empty() && unsafe { H5Dwrite(d.id, t.0, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.as_ptr() as *const c_void) } < 0 {
            return err(format!("{}: writing {path}", self.describe()));
        }
        Ok(d)
    }
}

/// Creates a dataset (the lock held by the caller).
fn create_dataset(loc: hid_t, describe: &str, path: &str, t: hid_t, dims: &[u64], layout: &Layout) -> Result<Dataset> {
    let c = cstr(path)?;
    unsafe {
        let space = if dims.is_empty() {
            Hid::new(H5Screate(H5S_SCALAR), H5Sclose, || "H5Screate".into())?
        } else {
            let maxd: Vec<u64> = match &layout.maxdims {
                None => dims.to_vec(),
                Some(m) if m.len() == dims.len() => m.iter().zip(dims).map(|(x, &d)| x.map_or(H5S_UNLIMITED, |x| x.max(d))).collect(),
                Some(m) => return err(format!("{describe}: {path}: maxdims {m:?} for shape {dims:?}")),
            };
            Hid::new(H5Screate_simple(dims.len() as i32, dims.as_ptr(), maxd.as_ptr()), H5Sclose, || format!("{describe}: {path}: dataspace {dims:?}"))?
        };
        let dcpl = Hid::new(H5Pcreate(H5P_CLS_DATASET_CREATE_ID_g), H5Pclose, || "H5Pcreate".into())?;
        if let Some(ch) = &layout.chunk {
            if ch.len() != dims.len() || H5Pset_chunk(dcpl.0, ch.len() as i32, ch.as_ptr()) < 0 {
                return err(format!("{describe}: {path}: chunk {ch:?} for shape {dims:?}"));
            }
            if layout.shuffle && H5Pset_shuffle(dcpl.0) < 0 {
                return err(format!("{describe}: {path}: shuffle"));
            }
            if let Some(level) = layout.deflate {
                if H5Pset_deflate(dcpl.0, level as c_uint) < 0 {
                    return err(format!("{describe}: {path}: deflate"));
                }
            }
        } else if layout.shuffle || layout.deflate.is_some() || layout.maxdims.is_some() {
            return err(format!("{describe}: {path}: filters and maximum dimensions need chunked storage"));
        }
        let id = H5Dcreate2(loc, c.as_ptr(), t, space.0, H5P_DEFAULT, dcpl.0, H5P_DEFAULT);
        if id < 0 {
            return err(format!("{describe}: creating dataset {path}"));
        }
        Ok(Dataset { id, name: format!("{describe}/{path}") })
    }
}

/// An open HDF5 file.
pub struct File {
    id: hid_t,
    path: String,
}

impl File {
    /// Opens an existing file read-only.
    pub fn open(path: impl AsRef<Path>) -> Result<File> {
        let p = path.as_ref().display().to_string();
        let c = cstr(&p)?;
        let _g = lock();
        let id = unsafe { H5Fopen(c.as_ptr(), H5F_ACC_RDONLY, H5P_DEFAULT) };
        if id < 0 {
            return err(format!("cannot open {p} as HDF5"));
        }
        Ok(File { id, path: p })
    }

    /// Creates a file, replacing one that exists.
    pub fn create(path: impl AsRef<Path>) -> Result<File> {
        let p = path.as_ref().display().to_string();
        let c = cstr(&p)?;
        let _g = lock();
        let id = unsafe { H5Fcreate(c.as_ptr(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT) };
        if id < 0 {
            return err(format!("cannot create {p}"));
        }
        Ok(File { id, path: p })
    }

    /// Closes the file, reporting a failure to flush it (dropping it closes it silently).
    pub fn close(self) -> Result<()> {
        let id = self.id;
        let p = self.path.clone();
        std::mem::forget(self);
        let _g = lock();
        if unsafe { H5Fclose(id) } < 0 {
            return err(format!("closing {p}"));
        }
        Ok(())
    }
}

impl Drop for File {
    fn drop(&mut self) {
        let _g = lock();
        unsafe { H5Fclose(self.id) };
    }
}

impl Object for File {
    fn hid(&self) -> hid_t {
        self.id
    }
    fn describe(&self) -> String {
        self.path.clone()
    }
}
impl Container for File {}

/// An open group.
pub struct Group {
    id: hid_t,
    name: String,
}

impl Drop for Group {
    fn drop(&mut self) {
        let _g = lock();
        unsafe { H5Gclose(self.id) };
    }
}

impl Object for Group {
    fn hid(&self) -> hid_t {
        self.id
    }
    fn describe(&self) -> String {
        self.name.clone()
    }
}
impl Container for Group {}

/// An open dataset.
pub struct Dataset {
    id: hid_t,
    name: String,
}

impl Drop for Dataset {
    fn drop(&mut self) {
        let _g = lock();
        unsafe { H5Dclose(self.id) };
    }
}

impl Object for Dataset {
    fn hid(&self) -> hid_t {
        self.id
    }
    fn describe(&self) -> String {
        self.name.clone()
    }
}

impl Dataset {
    /// The dimensions (empty for a scalar).
    pub fn shape(&self) -> Result<Vec<u64>> {
        Ok(self.space()?.1)
    }

    /// The maximum dimensions (`None` in an entry: unlimited).
    pub fn maxshape(&self) -> Result<Vec<Option<u64>>> {
        Ok(self.space()?.2.into_iter().map(|m| if m == H5S_UNLIMITED { None } else { Some(m) }).collect())
    }

    fn space(&self) -> Result<(i32, Vec<u64>, Vec<u64>)> {
        let _g = lock();
        unsafe {
            let s = Hid::new(H5Dget_space(self.id), H5Sclose, || format!("{}: H5Dget_space", self.name))?;
            Ok(space_dims(s.0))
        }
    }

    /// The number of elements.
    pub fn len(&self) -> Result<usize> {
        let (class, dims, _) = self.space()?;
        Ok(if class == H5S_SCALAR { 1 } else { n_elements(class, &dims) })
    }

    pub fn is_empty(&self) -> Result<bool> {
        Ok(self.len()? == 0)
    }

    /// What the file stores.
    pub fn dtype(&self) -> Result<Dtype> {
        let _g = lock();
        unsafe {
            let t = Hid::new(H5Dget_type(self.id), H5Tclose, || format!("{}: H5Dget_type", self.name))?;
            Ok(type_info(t.0))
        }
    }

    /// The chunk's dimensions (`None` unless chunked) and the filter pipeline.
    pub fn storage(&self) -> Result<(Option<Vec<u64>>, Vec<Filter>)> {
        let _g = lock();
        unsafe {
            let p = Hid::new(H5Dget_create_plist(self.id), H5Pclose, || format!("{}: H5Dget_create_plist", self.name))?;
            let chunk = if H5Pget_layout(p.0) == H5D_CHUNKED {
                let mut d = [0u64; 32];
                let n = H5Pget_chunk(p.0, 32, d.as_mut_ptr());
                Some(d[..n.max(0) as usize].to_vec())
            } else {
                None
            };
            let mut filters = Vec::new();
            for k in 0..H5Pget_nfilters(p.0).max(0) as c_uint {
                let mut flags = 0;
                let mut nv: usize = 16;
                let mut vals = [0 as c_uint; 16];
                let mut cfg = 0;
                let id = H5Pget_filter2(p.0, k, &mut flags, &mut nv, vals.as_mut_ptr(), 0, std::ptr::null_mut(), &mut cfg);
                filters.push(Filter { id, values: vals[..nv.min(16)].to_vec() });
            }
            Ok((chunk, filters))
        }
    }

    /// The values, converted to `T`, in row-major order.
    pub fn read<T: H5Num>(&self) -> Result<Vec<T>> {
        let n = self.len()?;
        let _g = lock();
        let mut v = vec![T::default(); n];
        if n > 0 && unsafe { H5Dread(self.id, T::native(), H5S_ALL, H5S_ALL, H5P_DEFAULT, v.as_mut_ptr() as *mut c_void) } < 0 {
            return err(format!("{}: reading as {}", self.name, std::any::type_name::<T>()));
        }
        Ok(v)
    }

    /// The strings (fixed or variable-length), in row-major order.
    pub fn read_strings(&self) -> Result<Vec<String>> {
        let _g = lock();
        unsafe {
            let t = Hid::new(H5Dget_type(self.id), H5Tclose, || format!("{}: H5Dget_type", self.name))?;
            let s = Hid::new(H5Dget_space(self.id), H5Sclose, || format!("{}: H5Dget_space", self.name))?;
            let id = self.id;
            read_strings_with(t.0, s.0, &self.name, &|mt, buf| H5Dread(id, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf))
        }
    }
}
