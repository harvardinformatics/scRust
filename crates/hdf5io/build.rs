//! Links libhdf5 2.2.0 from the conda env (`envs/rust-dev.yml`, M48; PLAN H-3). As
//! `crates/rcollate/build.rs` does for ICU, the search path propagates to dependents and the rpath
//! applies to this package's own test binaries (dependents set their own).

fn main() {
    println!("cargo:rerun-if-env-changed=CONDA_PREFIX");
    match std::env::var("CONDA_PREFIX") {
        Ok(prefix) if !prefix.is_empty() => {
            let lib = format!("{prefix}/lib");
            println!("cargo:rustc-link-search=native={lib}");
            println!("cargo:rustc-link-arg=-Wl,-rpath,{lib}");
        }
        _ => println!(
            "cargo:warning=CONDA_PREFIX is not set (source env.sh first); \
             linking libhdf5 from the system library path"
        ),
    }
    println!("cargo:rustc-link-lib=dylib=hdf5");
}
