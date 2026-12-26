//! The part of libhdf5's C API (2.2.0, the build pinned in `envs/rust-dev.yml`) that `hdf5io`
//! uses, declared from the headers in `$CONDA_PREFIX/include` (`H5*public.h`). Types: `hid_t` is
//! `int64_t`, `herr_t` and `htri_t` are `int`, `hsize_t` is `uint64_t`, `hbool_t` is `bool`. The
//! predefined types and property-list classes (`H5T_NATIVE_INT32` and so on) are macros over
//! global variables that `H5open()` sets; [`crate::init`] calls it before any use.

#![allow(non_upper_case_globals, non_camel_case_types, dead_code)]

use std::os::raw::{c_char, c_int, c_uint, c_void};

pub type hid_t = i64;
pub type herr_t = c_int;
pub type htri_t = c_int;
pub type hsize_t = u64;
pub type ssize_t = isize;

pub const H5P_DEFAULT: hid_t = 0;
pub const H5S_ALL: hid_t = 0;
pub const H5E_DEFAULT: hid_t = 0;
pub const H5F_ACC_RDONLY: c_uint = 0x0000;
pub const H5F_ACC_TRUNC: c_uint = 0x0002;
pub const H5F_ACC_EXCL: c_uint = 0x0004;
pub const H5S_UNLIMITED: hsize_t = u64::MAX;
pub const H5T_VARIABLE: usize = usize::MAX;

// H5S_class_t
pub const H5S_SCALAR: c_int = 0;
pub const H5S_SIMPLE: c_int = 1;
pub const H5S_NULL: c_int = 2;
// H5T_class_t
pub const H5T_INTEGER: c_int = 0;
pub const H5T_FLOAT: c_int = 1;
pub const H5T_STRING: c_int = 3;
// H5T_sign_t
pub const H5T_SGN_NONE: c_int = 0;
pub const H5T_SGN_2: c_int = 1;
// H5T_str_t
pub const H5T_STR_NULLTERM: c_int = 0;
pub const H5T_STR_NULLPAD: c_int = 1;
pub const H5T_STR_SPACEPAD: c_int = 2;
// H5T_cset_t
pub const H5T_CSET_ASCII: c_int = 0;
pub const H5T_CSET_UTF8: c_int = 1;
// H5I_type_t
pub const H5I_GROUP: c_int = 2;
pub const H5I_DATASET: c_int = 5;
// H5_index_t, H5_iter_order_t
pub const H5_INDEX_NAME: c_int = 0;
pub const H5_ITER_INC: c_int = 0;
// H5D_layout_t
pub const H5D_COMPACT: c_int = 0;
pub const H5D_CONTIGUOUS: c_int = 1;
pub const H5D_CHUNKED: c_int = 2;
// H5Z_filter_t
pub const H5Z_FILTER_DEFLATE: c_int = 1;
pub const H5Z_FILTER_SHUFFLE: c_int = 2;

#[repr(C)]
pub struct H5G_info_t {
    pub storage_type: c_int,
    pub nlinks: hsize_t,
    pub max_corder: i64,
    pub mounted: bool,
}

#[link(name = "hdf5")]
extern "C" {
    pub static H5T_NATIVE_INT8_g: hid_t;
    pub static H5T_NATIVE_UINT8_g: hid_t;
    pub static H5T_NATIVE_INT16_g: hid_t;
    pub static H5T_NATIVE_UINT16_g: hid_t;
    pub static H5T_NATIVE_INT32_g: hid_t;
    pub static H5T_NATIVE_UINT32_g: hid_t;
    pub static H5T_NATIVE_INT64_g: hid_t;
    pub static H5T_NATIVE_UINT64_g: hid_t;
    pub static H5T_NATIVE_FLOAT_g: hid_t;
    pub static H5T_NATIVE_DOUBLE_g: hid_t;
    pub static H5T_C_S1_g: hid_t;
    pub static H5P_CLS_DATASET_CREATE_ID_g: hid_t;

    pub fn H5open() -> herr_t;
    pub fn H5get_libversion(majnum: *mut c_uint, minnum: *mut c_uint, relnum: *mut c_uint) -> herr_t;
    pub fn H5Eset_auto2(estack_id: hid_t, func: *const c_void, client_data: *mut c_void) -> herr_t;

    pub fn H5Fopen(name: *const c_char, flags: c_uint, fapl_id: hid_t) -> hid_t;
    pub fn H5Fcreate(name: *const c_char, flags: c_uint, fcpl_id: hid_t, fapl_id: hid_t) -> hid_t;
    pub fn H5Fclose(file_id: hid_t) -> herr_t;

    pub fn H5Gopen2(loc_id: hid_t, name: *const c_char, gapl_id: hid_t) -> hid_t;
    pub fn H5Gcreate2(loc_id: hid_t, name: *const c_char, lcpl_id: hid_t, gcpl_id: hid_t, gapl_id: hid_t) -> hid_t;
    pub fn H5Gclose(group_id: hid_t) -> herr_t;
    pub fn H5Gget_info(loc_id: hid_t, ginfo: *mut H5G_info_t) -> herr_t;

    pub fn H5Lexists(loc_id: hid_t, name: *const c_char, lapl_id: hid_t) -> htri_t;
    pub fn H5Lget_name_by_idx(loc_id: hid_t, group_name: *const c_char, idx_type: c_int, order: c_int, n: hsize_t, name: *mut c_char, size: usize, lapl_id: hid_t) -> ssize_t;

    pub fn H5Oopen(loc_id: hid_t, name: *const c_char, lapl_id: hid_t) -> hid_t;
    pub fn H5Oclose(object_id: hid_t) -> herr_t;
    pub fn H5Iget_type(id: hid_t) -> c_int;

    pub fn H5Dopen2(loc_id: hid_t, name: *const c_char, dapl_id: hid_t) -> hid_t;
    pub fn H5Dcreate2(loc_id: hid_t, name: *const c_char, type_id: hid_t, space_id: hid_t, lcpl_id: hid_t, dcpl_id: hid_t, dapl_id: hid_t) -> hid_t;
    pub fn H5Dread(dset_id: hid_t, mem_type_id: hid_t, mem_space_id: hid_t, file_space_id: hid_t, dxpl_id: hid_t, buf: *mut c_void) -> herr_t;
    pub fn H5Dwrite(dset_id: hid_t, mem_type_id: hid_t, mem_space_id: hid_t, file_space_id: hid_t, dxpl_id: hid_t, buf: *const c_void) -> herr_t;
    pub fn H5Dget_space(dset_id: hid_t) -> hid_t;
    pub fn H5Dget_type(dset_id: hid_t) -> hid_t;
    pub fn H5Dget_create_plist(dset_id: hid_t) -> hid_t;
    pub fn H5Dclose(dset_id: hid_t) -> herr_t;

    pub fn H5Screate(type_: c_int) -> hid_t;
    pub fn H5Screate_simple(rank: c_int, dims: *const hsize_t, maxdims: *const hsize_t) -> hid_t;
    pub fn H5Sget_simple_extent_type(space_id: hid_t) -> c_int;
    pub fn H5Sget_simple_extent_ndims(space_id: hid_t) -> c_int;
    pub fn H5Sget_simple_extent_dims(space_id: hid_t, dims: *mut hsize_t, maxdims: *mut hsize_t) -> c_int;
    pub fn H5Sclose(space_id: hid_t) -> herr_t;

    pub fn H5Tcopy(type_id: hid_t) -> hid_t;
    pub fn H5Tset_size(type_id: hid_t, size: usize) -> herr_t;
    pub fn H5Tset_strpad(type_id: hid_t, strpad: c_int) -> herr_t;
    pub fn H5Tset_cset(type_id: hid_t, cset: c_int) -> herr_t;
    pub fn H5Tget_class(type_id: hid_t) -> c_int;
    pub fn H5Tget_size(type_id: hid_t) -> usize;
    pub fn H5Tget_sign(type_id: hid_t) -> c_int;
    pub fn H5Tis_variable_str(type_id: hid_t) -> htri_t;
    pub fn H5Tget_cset(type_id: hid_t) -> c_int;
    pub fn H5Tget_strpad(type_id: hid_t) -> c_int;
    pub fn H5Treclaim(type_id: hid_t, space_id: hid_t, plist_id: hid_t, buf: *mut c_void) -> herr_t;
    pub fn H5Tclose(type_id: hid_t) -> herr_t;

    pub fn H5Pcreate(cls_id: hid_t) -> hid_t;
    pub fn H5Pset_chunk(plist_id: hid_t, ndims: c_int, dim: *const hsize_t) -> herr_t;
    pub fn H5Pset_shuffle(plist_id: hid_t) -> herr_t;
    pub fn H5Pset_deflate(plist_id: hid_t, level: c_uint) -> herr_t;
    pub fn H5Pget_layout(plist_id: hid_t) -> c_int;
    pub fn H5Pget_chunk(plist_id: hid_t, max_ndims: c_int, dim: *mut hsize_t) -> c_int;
    pub fn H5Pget_nfilters(plist_id: hid_t) -> c_int;
    pub fn H5Pget_filter2(plist_id: hid_t, idx: c_uint, flags: *mut c_uint, cd_nelmts: *mut usize, cd_values: *mut c_uint, namelen: usize, name: *mut c_char, filter_config: *mut c_uint) -> c_int;
    pub fn H5Pclose(plist_id: hid_t) -> herr_t;

    pub fn H5Acreate2(loc_id: hid_t, attr_name: *const c_char, type_id: hid_t, space_id: hid_t, acpl_id: hid_t, aapl_id: hid_t) -> hid_t;
    pub fn H5Aopen(obj_id: hid_t, attr_name: *const c_char, aapl_id: hid_t) -> hid_t;
    pub fn H5Aexists(obj_id: hid_t, attr_name: *const c_char) -> htri_t;
    pub fn H5Awrite(attr_id: hid_t, type_id: hid_t, buf: *const c_void) -> herr_t;
    pub fn H5Aread(attr_id: hid_t, type_id: hid_t, buf: *mut c_void) -> herr_t;
    pub fn H5Aget_space(attr_id: hid_t) -> hid_t;
    pub fn H5Aget_type(attr_id: hid_t) -> hid_t;
    pub fn H5Aget_name_by_idx(loc_id: hid_t, obj_name: *const c_char, idx_type: c_int, order: c_int, n: hsize_t, name: *mut c_char, size: usize, lapl_id: hid_t) -> ssize_t;
    pub fn H5Aclose(attr_id: hid_t) -> herr_t;
}
