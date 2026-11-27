//! Compiles the C shim and links against an installed htslib.
//!
//! `HTSLIB_DIR` selects the htslib installation prefix (default `/usr/local`).

use std::env;
use std::path::PathBuf;

fn main() {
    println!("cargo:rerun-if-env-changed=HTSLIB_DIR");
    println!("cargo:rerun-if-changed=csrc/shim.c");

    let prefix = PathBuf::from(env::var("HTSLIB_DIR").unwrap_or_else(|_| "/usr/local".into()));
    let include = prefix.join("include");
    let lib = ["lib", "lib64"]
        .iter()
        .map(|d| prefix.join(d))
        .find(|d| d.join("libhts.so").exists() || d.join("libhts.a").exists())
        .unwrap_or_else(|| prefix.join("lib"));

    if !include.join("htslib/sam.h").exists() {
        panic!(
            "htslib headers not found under {} - set HTSLIB_DIR to the htslib install prefix",
            include.display()
        );
    }

    cc::Build::new()
        .file("csrc/shim.c")
        .include(&include)
        .warnings(true)
        .extra_warnings(true)
        .compile("thkshim");

    println!("cargo:rustc-link-search=native={}", lib.display());
    println!("cargo:rustc-link-lib=dylib=hts");
    println!("cargo:rustc-link-arg=-Wl,-rpath,{}", lib.display());
}
