//! HDF5 nodes as PyTables 3.7.0 writes them, for CellBender's `.h5` files (M50): its groups,
//! `create_carray` (chunked, the shuffle and deflate filters) and `create_array` (contiguous),
//! with their attributes (`CLASS`, `VERSION`, `TITLE`, `FLAVOR`) and PyTables' own chunk shape
//! (`Leaf._calc_chunkshape`, `leaf.calc_chunksize`).

use hdf5io::{Container, Cset, Dataset, Group, H5Num, Layout, Object, Result, StrPad, StrType};

/// What a PyTables leaf's data is read back as (`FLAVOR`): numpy arrays, or Python lists and scalars.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Flavor {
    Numpy,
    Python,
}

/// A fixed-length string type as numpy's `S<size>` (PyTables: `NullTerm`, ASCII).
pub fn s_type(size: usize) -> StrType {
    StrType { size: size.max(1), cset: Cset::Ascii, pad: StrPad::NullTerm }
}

/// The root group's attributes, as `tables.open_file(path, "w", title=title)` sets them.
pub fn root_attrs(f: &impl Object, title: &str) -> Result<()> {
    f.write_attr_str("CLASS", "GROUP", Cset::Utf8)?;
    f.write_attr_str("PYTABLES_FORMAT_VERSION", "2.1", Cset::Utf8)?;
    f.write_attr_str("TITLE", title, Cset::Utf8)?;
    f.write_attr_str("VERSION", "1.0", Cset::Utf8)
}

/// `f.create_group(parent, name, title)`.
pub fn group(parent: &impl Container, name: &str, title: &str) -> Result<Group> {
    let g = parent.create_group(name)?;
    g.write_attr_str("CLASS", "GROUP", Cset::Utf8)?;
    g.write_attr_str("TITLE", title, Cset::Utf8)?;
    g.write_attr_str("VERSION", "1.0", Cset::Utf8)?;
    Ok(g)
}

/// The number of decimal digits of `x` minus one: `int(math.log10(x))` for `1 <= x <= 10**7`.
fn zone(x: u64) -> u32 {
    let mut z = 0;
    let mut v = x;
    while v >= 10 {
        v /= 10;
        z += 1;
    }
    z
}

/// PyTables' chunk shape for a leaf of shape `dims` and items of `itemsize` bytes
/// (`Leaf._calc_chunkshape(expectedrows=nrows, rowsize, itemsize)`).
pub fn chunkshape(dims: &[u64], itemsize: usize) -> Vec<u64> {
    if dims.is_empty() {
        return vec![1];
    }
    let rowsize = itemsize as u64 * dims[1..].iter().product::<u64>();
    let mb = (dims[0] * rowsize) / (1024 * 1024);
    let mb = mb.clamp(1, 10_000_000);
    // calc_chunksize: csformula(10**zone) * 8 = 8 KB * 2**zone * 8
    let chunksize = 8192u64 * (1u64 << zone(mb)) * 8;
    let chunknitems = (chunksize / itemsize as u64).max(1);
    let mut shape = dims.to_vec();
    shape[0] = 1;
    let n: u64 = shape.iter().product();
    if n <= chunknitems {
        shape[0] = chunknitems / n;
        return shape;
    }
    for j in 0..shape.len() {
        shape[j] = 1;
        let n: u64 = shape.iter().product();
        if n <= chunknitems {
            shape[j] = chunknitems / n;
            return shape;
        }
    }
    let last = shape.len() - 1;
    shape[last] = chunknitems;
    shape
}

/// A CArray's storage: PyTables' chunk shape, the maximum dimensions raised to the chunk's
/// (`H5ARRAYmake`, src/H5ARRAY.c: `maxdims[i] = max(dims[i], dims_chunk[i])`), deflate level 1,
/// the shuffle filter if `shuffle`.
fn carray_layout(dims: &[u64], itemsize: usize, shuffle: bool) -> Layout {
    let chunk = chunkshape(dims, itemsize);
    let maxdims = dims.iter().zip(&chunk).map(|(&d, &c)| Some(d.max(c))).collect();
    Layout { chunk: Some(chunk), maxdims: Some(maxdims), shuffle, deflate: Some(1) }
}

// PyTables writes a CArray's attributes in ASCII, a group's and an Array's in UTF-8 (as found in
// CellBender's files).
fn carray_attrs(d: &Dataset) -> Result<()> {
    d.write_attr_str("CLASS", "CARRAY", Cset::Ascii)?;
    d.write_attr_str("VERSION", "1.1", Cset::Ascii)?;
    d.write_attr_str_typed("TITLE", None, s_type(1))
}

fn array_attrs(d: &Dataset, flavor: Flavor) -> Result<()> {
    d.write_attr_str("CLASS", "ARRAY", Cset::Utf8)?;
    d.write_attr_str("VERSION", "2.4", Cset::Utf8)?;
    d.write_attr_str_typed("TITLE", None, StrType { size: 1, cset: Cset::Utf8, pad: StrPad::NullTerm })?;
    d.write_attr_str("FLAVOR", if flavor == Flavor::Numpy { "numpy" } else { "python" }, Cset::Utf8)
}

/// `f.create_carray(parent, name, obj=data, filters=Filters(complevel=1, complib='zlib', shuffle=shuffle))`.
pub fn carray<T: H5Num>(parent: &impl Container, name: &str, data: &[T], dims: &[u64], shuffle: bool) -> Result<Dataset> {
    let d = parent.write(name, data, dims, &carray_layout(dims, std::mem::size_of::<T>(), shuffle))?;
    carray_attrs(&d)?;
    Ok(d)
}

/// [`carray`] of fixed-length strings of `size` bytes.
pub fn carray_strings(parent: &impl Container, name: &str, data: &[String], size: usize, shuffle: bool) -> Result<Dataset> {
    let st = s_type(size);
    let dims = [data.len() as u64];
    let d = parent.write_strings(name, data, st, &dims, &carray_layout(&dims, st.size, shuffle))?;
    carray_attrs(&d)?;
    Ok(d)
}

/// `f.create_array(parent, name, obj)`: contiguous, no filters; `dims` empty for a scalar.
pub fn array<T: H5Num>(parent: &impl Container, name: &str, data: &[T], dims: &[u64], flavor: Flavor) -> Result<Dataset> {
    let d = parent.write(name, data, dims, &Layout::contiguous())?;
    array_attrs(&d, flavor)?;
    Ok(d)
}

/// [`array`] of fixed-length strings of `size` bytes, one dimension.
pub fn array_strings(parent: &impl Container, name: &str, data: &[String], size: usize, flavor: Flavor) -> Result<Dataset> {
    let d = parent.write_strings(name, data, s_type(size), &[data.len() as u64], &Layout::contiguous())?;
    array_attrs(&d, flavor)?;
    Ok(d)
}

#[cfg(test)]
mod tests {
    use super::chunkshape;

    #[test]
    fn chunkshapes_as_cellbender_files_have_them() {
        // shapes and chunks seen in CellBender's outputs (the test sample, obOLsample1's posterior)
        assert_eq!(chunkshape(&[63782], 4), vec![16384]);
        assert_eq!(chunkshape(&[20000], 18), vec![3640]);
        assert_eq!(chunkshape(&[2000], 15), vec![4369]);
        assert_eq!(chunkshape(&[2000], 14), vec![4681]);
        assert_eq!(chunkshape(&[383], 8), vec![8192]);
        assert_eq!(chunkshape(&[383, 64], 8), vec![128, 64]);
        assert_eq!(chunkshape(&[127599423], 4), vec![65536]);
        assert_eq!(chunkshape(&[127599423], 8), vec![32768]);
        assert_eq!(chunkshape(&[2], 8), vec![8192]);
    }
}
