// Build number: a counter in BUILD_NO is raised every time this script runs, i.e. at every build after a source change; the
// number goes into the executable (`hesjc --version`) and into the files it writes. The count started from 1750.
use std::path::Path;

fn main() {
    for p in ["src", "Cargo.toml", "../hesjc_core/src", "../hesjc_r3/src", "../hesjc_bam/src", "../hesjc_align/src", "../hesjc_scan/src", "../../../hetools/crates/he_yml/src"] {
        println!("cargo:rerun-if-changed={p}");
    }
    // a release pins one number for every platform it builds: HESJC_BUILD_NO, BUILD_NO is not raised
    println!("cargo:rerun-if-env-changed=HESJC_BUILD_NO");
    let pinned: Option<u32> = std::env::var("HESJC_BUILD_NO").ok().and_then(|s| s.trim().parse().ok());
    let f = Path::new(&std::env::var("CARGO_MANIFEST_DIR").unwrap()).join("BUILD_NO");
    let cur: u32 = std::fs::read_to_string(&f).ok().and_then(|s| s.trim().parse().ok()).unwrap_or(1749);
    let next = cur + 1;
    // a read-only checkout keeps the old number instead of failing the build
    let n = match pinned {
        Some(n) => n,
        None if std::fs::write(&f, format!("{next}\n")).is_ok() => next,
        None => cur.max(1750),
    };
    println!("cargo:rustc-env=HESJC_BUILD={n}");
    // the version is <major>.<minor>.<build>; the last number in Cargo.toml is not used
    let v = |k: &str| std::env::var(k).unwrap();
    println!("cargo:rustc-env=HESJC_VERSION={}.{}.{n}", v("CARGO_PKG_VERSION_MAJOR"), v("CARGO_PKG_VERSION_MINOR"));
}
