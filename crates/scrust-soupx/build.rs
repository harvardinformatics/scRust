//! Records the conda env's `lib/` as the rpath of this package's binary and tests, so they find the R env's
//! ICU 78.3 (rcollate) at run time, as crates/scrust/build.rs does for OpenBLAS.
fn main() {
    println!("cargo:rerun-if-env-changed=CONDA_PREFIX");
    if let Ok(prefix) = std::env::var("CONDA_PREFIX") {
        if !prefix.is_empty() {
            println!("cargo:rustc-link-arg=-Wl,-rpath,{prefix}/lib");
        }
    }
}
