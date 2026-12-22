//! Records which commit the CLI was built from (`carapace version`), so a frontend can require the exact engine its own wasm was built
//! from. A release build sets CARAPACE_COMMIT and CARAPACE_RELEASE itself; otherwise git is asked, and a tree with uncommitted changes
//! is marked dirty.
use std::process::Command;

fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git").args(args).output().ok()?;
    out.status
        .success()
        .then(|| String::from_utf8_lossy(&out.stdout).trim().to_owned())
}

fn main() {
    println!("cargo:rerun-if-env-changed=CARAPACE_COMMIT");
    println!("cargo:rerun-if-env-changed=CARAPACE_RELEASE");
    if let Some(dir) = git(&["rev-parse", "--git-dir"]) {
        let dir = std::path::Path::new(&dir);
        let dir = if dir.is_absolute() {
            dir.to_path_buf()
        } else {
            std::path::Path::new("..").join(dir)
        };
        println!("cargo:rerun-if-changed={}", dir.join("HEAD").display());
        println!("cargo:rerun-if-changed={}", dir.join("index").display());
        println!("cargo:rerun-if-changed={}", dir.join("refs").display());
    }
    // Editing the engine's sources changes whether the tree is dirty (git's index only changes on staging or committing).
    for src in [
        "src",
        "../core/src",
        "../input/src",
        "../mesh2d/src",
        "../areamesh/src",
        "../Cargo.toml",
        "../Cargo.lock",
    ] {
        println!("cargo:rerun-if-changed={src}");
    }
    if std::env::var("CARAPACE_COMMIT").is_err() {
        if let Some(commit) = git(&["rev-parse", "HEAD"]) {
            println!("cargo:rustc-env=CARAPACE_COMMIT={commit}");
        }
        let dirty =
            git(&["status", "--porcelain", "--untracked-files=no"]).is_some_and(|s| !s.is_empty());
        println!("cargo:rustc-env=CARAPACE_DIRTY={dirty}");
    }
}
