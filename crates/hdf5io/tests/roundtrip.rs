//! Writing and reading back through libhdf5 (M48): every type, rank and layout `hdf5io` writes,
//! the attributes as PyTables writes them, and the errors.

use hdf5io::{Container, Cset, Dtype, File, Filter, Kind, Layout, Object, StrPad, StrType};
use std::path::PathBuf;

fn tmp(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("hdf5io");
    std::fs::create_dir_all(&d).unwrap();
    d.join(name)
}

#[test]
fn library_is_2_2_0() {
    assert_eq!(hdf5io::library_version(), (2, 2, 0));
}

#[test]
fn numbers_round_trip() {
    let path = tmp("numbers.h5");
    {
        let f = File::create(&path).unwrap();
        let g = f.create_group("matrix").unwrap();
        let ints: Vec<i32> = (0..1000).map(|k| k * 7 - 300).collect();
        let layout = Layout { chunk: Some(vec![128]), maxdims: Some(vec![None]), shuffle: true, deflate: Some(1) };
        g.write("data", &ints, &[1000], &layout).unwrap();
        let big: Vec<i64> = vec![0, 1, i64::MAX, i64::MIN, -5];
        g.write("big", &big, &[5], &Layout::contiguous()).unwrap();
        let m: Vec<f64> = (0..12).map(|k| k as f64 / 3.0).collect();
        g.write("m", &m, &[3, 4], &Layout { chunk: Some(vec![2, 4]), maxdims: None, shuffle: false, deflate: Some(6) }).unwrap();
        f.write("scalar", &[0.1f32], &[], &Layout::contiguous()).unwrap();
        f.write("empty", &Vec::<u8>::new(), &[0], &Layout::contiguous()).unwrap();
        f.close().unwrap();
    }
    let f = File::open(&path).unwrap();
    assert_eq!(f.members().unwrap(), vec!["empty", "matrix", "scalar"]);
    assert_eq!(f.kind("matrix").unwrap(), Kind::Group);
    assert_eq!(f.kind("matrix/data").unwrap(), Kind::Dataset);
    assert!(f.exists("matrix/data").unwrap());
    assert!(!f.exists("matrix/nothing").unwrap());
    assert!(!f.exists("nogroup/data").unwrap());
    let g = f.group("matrix").unwrap();
    assert_eq!(g.members().unwrap(), vec!["big", "data", "m"]);
    let d = g.dataset("data").unwrap();
    assert_eq!(d.dtype().unwrap(), Dtype::Int { size: 4, signed: true });
    assert_eq!(d.shape().unwrap(), vec![1000]);
    assert_eq!(d.maxshape().unwrap(), vec![None]);
    let (chunk, filters) = d.storage().unwrap();
    assert_eq!(chunk, Some(vec![128]));
    assert_eq!(filters, vec![Filter { id: 2, values: vec![4] }, Filter { id: 1, values: vec![1] }]);
    let back: Vec<i32> = d.read().unwrap();
    assert_eq!(back, (0..1000).map(|k| k * 7 - 300).collect::<Vec<i32>>());
    // HDF5 converts on reading: int32 to float64 exactly
    let asf: Vec<f64> = d.read().unwrap();
    assert_eq!(asf[1], -293.0);
    let big: Vec<i64> = g.dataset("big").unwrap().read().unwrap();
    assert_eq!(big, vec![0, 1, i64::MAX, i64::MIN, -5]);
    let m = g.dataset("m").unwrap();
    assert_eq!(m.shape().unwrap(), vec![3, 4]);
    assert_eq!(m.maxshape().unwrap(), vec![Some(3), Some(4)]);
    let mv: Vec<f64> = m.read().unwrap();
    assert_eq!(mv.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), (0..12).map(|k| (k as f64 / 3.0).to_bits()).collect::<Vec<_>>());
    let s = f.dataset("scalar").unwrap();
    assert_eq!(s.shape().unwrap(), Vec::<u64>::new());
    assert_eq!(s.len().unwrap(), 1);
    assert_eq!(s.read::<f32>().unwrap(), vec![0.1f32]);
    assert_eq!(s.storage().unwrap().0, None);
    assert_eq!(f.dataset("empty").unwrap().read::<u8>().unwrap(), Vec::<u8>::new());
}

#[test]
fn strings_round_trip() {
    let path = tmp("strings.h5");
    let bcs: Vec<String> = vec!["AAACCTGAGAAACCAT-1".into(), "".into(), "TTT".into(), "ÅÄÖ".into()];
    {
        let f = File::create(&path).unwrap();
        let st = StrType { size: 18, cset: Cset::Ascii, pad: StrPad::NullTerm };
        f.write_strings("barcodes", &bcs, st, &[4], &Layout { chunk: Some(vec![3]), maxdims: Some(vec![Some(10)]), shuffle: true, deflate: Some(6) }).unwrap();
        let st = StrType { size: 6, cset: Cset::Utf8, pad: StrPad::NullPad };
        f.write_strings("padded", &["ab".to_string(), "abcdef".to_string()], st, &[2], &Layout::contiguous()).unwrap();
        let st = StrType { size: 4, cset: Cset::Ascii, pad: StrPad::SpacePad };
        f.write_strings("spaced", &["ab".to_string(), "abcd".to_string()], st, &[2], &Layout::contiguous()).unwrap();
        // too long for its type
        let st = StrType { size: 2, cset: Cset::Ascii, pad: StrPad::NullTerm };
        assert!(f.write_strings("bad", &["abc".to_string()], st, &[1], &Layout::contiguous()).is_err());
        f.close().unwrap();
    }
    let f = File::open(&path).unwrap();
    let d = f.dataset("barcodes").unwrap();
    assert_eq!(d.dtype().unwrap(), Dtype::Str { size: Some(18), cset: Cset::Ascii, pad: StrPad::NullTerm });
    assert_eq!(d.maxshape().unwrap(), vec![Some(10)]);
    assert_eq!(d.read_strings().unwrap(), bcs);
    let p = f.dataset("padded").unwrap();
    assert_eq!(p.dtype().unwrap(), Dtype::Str { size: Some(6), cset: Cset::Utf8, pad: StrPad::NullPad });
    assert_eq!(p.read_strings().unwrap(), vec!["ab", "abcdef"]);
    assert_eq!(f.dataset("spaced").unwrap().read_strings().unwrap(), vec!["ab", "abcd"]);
    assert!(!f.exists("bad").unwrap() || f.dataset("bad").unwrap().read_strings().unwrap() != vec!["abc"]);
    assert!(d.read::<i32>().is_err());
}

#[test]
fn attributes_as_pytables_writes_them() {
    let path = tmp("attrs.h5");
    {
        let f = File::create(&path).unwrap();
        f.write_attr_str("CLASS", "GROUP", Cset::Utf8).unwrap();
        f.write_attr_str("VERSION", "1.0", Cset::Utf8).unwrap();
        let g = f.create_group("droplet_latents").unwrap();
        let d = g.write("cell_probability", &[0.25f64, 0.5], &[2], &Layout::contiguous()).unwrap();
        d.write_attr_str("CLASS", "EARRAY", Cset::Ascii).unwrap();
        d.write_attr_str_typed("TITLE", None, StrType { size: 1, cset: Cset::Ascii, pad: StrPad::NullTerm }).unwrap();
        d.write_attr_num("count", &[3i64], true).unwrap();
        d.write_attr_num("range", &[1.5f64, 2.5], false).unwrap();
        f.close().unwrap();
    }
    let f = File::open(&path).unwrap();
    assert_eq!(f.attr_names().unwrap(), vec!["CLASS", "VERSION"]);
    assert_eq!(f.attr_strings("CLASS").unwrap(), vec!["GROUP"]);
    assert_eq!(f.attr_info("CLASS").unwrap(), (Dtype::Str { size: Some(5), cset: Cset::Utf8, pad: StrPad::NullTerm }, Some(vec![])));
    let d = f.group("droplet_latents").unwrap().dataset("cell_probability").unwrap();
    assert_eq!(d.attr_names().unwrap(), vec!["CLASS", "TITLE", "count", "range"]);
    assert_eq!(d.attr_strings("CLASS").unwrap(), vec!["EARRAY"]);
    assert_eq!(d.attr_info("TITLE").unwrap(), (Dtype::Str { size: Some(1), cset: Cset::Ascii, pad: StrPad::NullTerm }, None));
    assert_eq!(d.attr_strings("TITLE").unwrap(), Vec::<String>::new());
    assert_eq!(d.attr_num::<i64>("count").unwrap(), vec![3]);
    assert_eq!(d.attr_num::<f64>("range").unwrap(), vec![1.5, 2.5]);
    assert!(d.has_attr("count").unwrap());
    assert!(!d.has_attr("nothing").unwrap());
    assert!(d.attr_strings("nothing").is_err());
}

#[test]
fn errors_name_the_object() {
    let e = File::open(tmp("does_not_exist.h5")).err().unwrap();
    assert!(e.0.contains("cannot open"), "{e}");
    let not_h5 = tmp("not_h5.h5");
    std::fs::write(&not_h5, b"fake filtered cellbender output").unwrap();
    assert!(File::open(&not_h5).is_err());
    let path = tmp("errors.h5");
    let f = File::create(&path).unwrap();
    let e = f.dataset("missing").err().unwrap();
    assert!(e.0.contains("no dataset missing"), "{e}");
    assert!(f.write("x", &[1i32, 2], &[3], &Layout::contiguous()).is_err());
    assert!(f.write("y", &[1i32], &[1], &Layout { chunk: None, maxdims: None, shuffle: true, deflate: None }).is_err());
    let io: std::io::Error = e.into();
    assert_eq!(io.kind(), std::io::ErrorKind::InvalidData);
}

#[test]
fn threads_share_the_library() {
    let handles: Vec<_> = (0..8)
        .map(|t| {
            std::thread::spawn(move || {
                let path = tmp(&format!("thread{t}.h5"));
                let f = File::create(&path).unwrap();
                let v: Vec<u32> = (0..500).map(|k| k * t).collect();
                f.write("v", &v, &[500], &Layout { chunk: Some(vec![64]), maxdims: None, shuffle: true, deflate: Some(4) }).unwrap();
                f.close().unwrap();
                let back: Vec<u32> = File::open(&path).unwrap().dataset("v").unwrap().read().unwrap();
                assert_eq!(back, v);
            })
        })
        .collect();
    for h in handles {
        h.join().unwrap();
    }
}
