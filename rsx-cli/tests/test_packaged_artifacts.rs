//! The crate carries copies of repository files so that a crates.io build
//! embeds real content in run archives. Keep them identical.
use std::path::Path;

#[test]
fn packaged_copies_match_the_repository() {
    let krate = Path::new(env!("CARGO_MANIFEST_DIR"));
    let root = krate.join("..");
    // Outside the repository (packaged crate) there is nothing to compare.
    if !root.join("rsx-python").is_dir() {
        return;
    }
    for (copy, original) in [
        ("LICENSE", "LICENSE"),
        ("CITATION.cff", "CITATION.cff"),
        (
            "run-profile-v1.schema.json",
            "rsx-python/schema/run-profile-v1.schema.json",
        ),
    ] {
        assert_eq!(
            std::fs::read(krate.join(copy)).unwrap(),
            std::fs::read(root.join(original)).unwrap(),
            "rsx-cli/{copy} differs from {original}"
        );
    }
}
