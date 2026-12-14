use std::process::Command;

fn output(command: &str, arguments: &[&str]) -> String {
    Command::new(command)
        .args(arguments)
        .output()
        .ok()
        .filter(|result| result.status.success())
        .map(|result| String::from_utf8_lossy(&result.stdout).trim().to_owned())
        .filter(|value| !value.is_empty())
        .unwrap_or_else(|| "unknown".to_owned())
}

fn output_allow_empty(command: &str, arguments: &[&str]) -> Option<String> {
    Command::new(command)
        .args(arguments)
        .output()
        .ok()
        .filter(|result| result.status.success())
        .map(|result| String::from_utf8_lossy(&result.stdout).trim().to_owned())
}

fn main() {
    let commit = output("git", &["-C", "..", "rev-parse", "HEAD"]);
    let dirty = match output_allow_empty("git", &["-C", "..", "status", "--porcelain"]) {
        None => "unknown",
        Some(status) if status.is_empty() => "false",
        Some(_) => "true",
    };
    println!("cargo:rustc-env=RSX_GIT_COMMIT={commit}");
    println!("cargo:rustc-env=RSX_GIT_DIRTY={dirty}");
    println!(
        "cargo:rustc-env=RSX_RUSTC_VERSION={}",
        output("rustc", &["--version"])
    );
    println!(
        "cargo:rustc-env=RSX_BUILD_TARGET={}",
        std::env::var("TARGET").unwrap_or_else(|_| "unknown".to_owned())
    );
    println!("cargo:rerun-if-changed=../.git/HEAD");
    println!("cargo:rerun-if-changed=../.git/index");

    // Windows defaults to a 1 MB main-thread stack, whereas Linux/macOS provide
    // 8 MB. Debug builds of the 20-subcommand clap parser + dispatch exceed 1 MB
    // and abort with STATUS_STACK_OVERFLOW (0xc00000fd) unless we match 8 MB.
    let target_os = std::env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();
    let target_env = std::env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default();
    if target_os == "windows" {
        if target_env == "msvc" {
            println!("cargo:rustc-link-arg=/STACK:8388608");
        } else if target_env == "gnu" {
            println!("cargo:rustc-link-arg=-Wl,--stack,8388608");
        }
    }

    let manifest_dir = std::path::PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").unwrap());
    let out_dir = std::path::PathBuf::from(std::env::var("OUT_DIR").unwrap());
    let workspace_root = manifest_dir.parent();

    // Stage reproducibility archive artifacts into OUT_DIR so `rsx-cli` builds
    // identically both inside the monorepo workspace and as a standalone
    // crates.io package (`cargo publish` / `cargo install rsx-cli`).
    let artifacts: [(&str, &[&str], &[u8]); 5] = [
        (
            "Cargo.lock",
            &["Cargo.lock", "../Cargo.lock"],
            b"# Cargo.lock unavailable in standalone source build\n",
        ),
        (
            "pixi.lock",
            &["pixi.lock", "../pixi.lock"],
            b"# pixi.lock is omitted from crates.io source tarballs\n",
        ),
        (
            "CITATION.cff",
            &["CITATION.cff", "../CITATION.cff"],
            b"cff-version: 1.2.0\ntitle: rsx\ndoi: 10.1186/s12859-026-06628-4\n",
        ),
        ("LICENSE", &["LICENSE", "../LICENSE"], b"GPL-3.0-or-later\n"),
        (
            "run-profile-v1.schema.json",
            &[
                "run-profile-v1.schema.json",
                "../rsx-python/schema/run-profile-v1.schema.json",
            ],
            b"{}\n",
        ),
    ];

    for (out_name, candidates, fallback) in artifacts {
        let mut content = None;
        for rel in candidates {
            let path = if let Some(stripped) = rel.strip_prefix("../") {
                workspace_root.map(|root| root.join(stripped))
            } else {
                Some(manifest_dir.join(rel))
            };
            if let Some(p) = path
                && p.is_file()
                && let Ok(bytes) = std::fs::read(&p)
            {
                println!("cargo:rerun-if-changed={}", p.display());
                content = Some(bytes);
                break;
            }
        }
        std::fs::write(
            out_dir.join(out_name),
            content.as_deref().unwrap_or(fallback),
        )
        .unwrap();
    }
}
