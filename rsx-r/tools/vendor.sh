#!/bin/sh
# Produce a self-contained, CRAN-submittable rsxr by vendoring the Rust
# dependency tree into src/rust/vendor and compressing it to vendor.tar.xz.
#
# Modes:
#   Default (crates.io mode): rewrites rsxcore to its published crates.io
#   version and vendors the entire dependency graph.
#   RSXR_VENDOR_STAGED=1 (bundled-core mode): stages the monorepo rsxcore into
#   src/rust/rsxcore and vendors all crates.io transitive dependencies offline.
#
# Usage:
#   RSX_CORE_VERSION=0.3.1 tools/vendor.sh
#   RSXR_VENDOR_STAGED=1 tools/vendor.sh

set -e

PKG_DIR=$(cd "$(dirname "$0")/.." && pwd)
RUST_DIR="${PKG_DIR}/src/rust"

WS_VERSION="0.3.1"
if [ -f "${PKG_DIR}/../Cargo.toml" ]; then
  v=$(sed -n 's/^version = "\([^"]*\)"/\1/p' "${PKG_DIR}/../Cargo.toml" | head -1)
  [ -n "$v" ] && WS_VERSION="$v"
fi
RSX_CORE_VERSION="${RSX_CORE_VERSION:-${WS_VERSION}}"

if [ "${RSXR_VENDOR_STAGED:-0}" = "1" ]; then
  RSXR_FORCE_STAGE=1 sh "${PKG_DIR}/tools/stage_rsxcore.sh" "${PKG_DIR}"
  cd "${RUST_DIR}"
  echo "rsxr/vendor: vendoring crates.io dependencies for staged rsxcore ${RSX_CORE_VERSION}"
else
  cd "${RUST_DIR}"
  echo "rsxr/vendor: targeting rsxcore ${RSX_CORE_VERSION} from crates.io"

  # Confirm the published crate exists before rewriting the manifest.
  if ! cargo search rsxcore 2>/dev/null | grep -q "^rsxcore = \"${RSX_CORE_VERSION}\""; then
    echo "WARNING: rsxcore ${RSX_CORE_VERSION} not confirmed on crates.io." >&2
    echo "Publish rsxcore (with the C API) before vendoring, set RSX_CORE_VERSION," >&2
    echo "or run with RSXR_VENDOR_STAGED=1 to vendor against staged src/rust/rsxcore." >&2
  fi

  # Rewrite the path dependency to the crates.io version (kept reversible: the
  # committed Cargo.toml uses the path dep for in-repo development).
  cp Cargo.toml Cargo.toml.dev.bak
  sed -i.tmp \
    "s|^rsxcore = .*|rsxcore = { version = \"${RSX_CORE_VERSION}\", default-features = false, features = [\"parallel\"] }|" \
    Cargo.toml
  rm -f Cargo.toml.tmp
fi

# Vendor the full dependency tree and write the offline source replacement.
cargo generate-lockfile
cargo vendor --versioned-dirs vendor > "${PKG_DIR}/src/cargo_vendor_config.toml"

# Acknowledge vendored crate authors/licenses (CRAN policy). cargo-about or
# cargo-license, when present, produces a more complete attribution file.
if command -v cargo-about >/dev/null 2>&1; then
  cargo about generate --format json > "${PKG_DIR}/inst/AUTHORS.json" 2>/dev/null || true
fi

# Compress for shipping with maximum xz compression (CRAN 5 MB tarball limit);
# the committed tree keeps vendor/ out of git.
tar --create --file - vendor | xz -9e > vendor.tar.xz
rm -rf vendor

ls -lh vendor.tar.xz
echo "rsxr/vendor: wrote src/rust/vendor.tar.xz and src/cargo_vendor_config.toml"
if [ -f Cargo.toml.dev.bak ]; then
  echo "rsxr/vendor: restore the dev manifest with 'mv src/rust/Cargo.toml.dev.bak src/rust/Cargo.toml' if needed"
fi
