//! Links ICU 78.3 from the conda env (`envs/rust-dev.yml` pins the R reference env's exact build,
//! M42): R's `Scollate` compares strings with ICU's collator, so the port calls the same library.
//! As `crates/rcompat/build.rs` does for OpenBLAS, the search path propagates to dependents and the
//! rpath applies to this package's own test binaries (dependents set their own).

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
             linking ICU from the system library path"
        ),
    }
    println!("cargo:rustc-link-lib=dylib=icui18n");
    println!("cargo:rustc-link-lib=dylib=icuuc");
}
