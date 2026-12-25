#!/usr/bin/env bash
# Install a program that the release workflow needs into ~/.cargo/bin, after a check of the
# download against the SHA256 below.
#
#   install_pinned.sh dist|rustup TARGET_TRIPLE
#
# The version of dist is the one in dist-workspace.toml. A new version needs the sums of its files:
# https://github.com/axodotdev/cargo-dist/releases lists those of dist, and
# https://static.rust-lang.org/rustup/archive/VERSION/TRIPLE/rustup-init.sha256 has that of rustup.
set -euo pipefail
workspace=$(dirname "${BASH_SOURCE[0]}")/../../dist-workspace.toml
DIST=$(sed -n 's/^cargo-dist-version = "\(.*\)"$/\1/p' "$workspace")
RUSTUP=1.29.4

program=${1:-} triple=${2:-}
case "$program $triple" in
  "dist aarch64-apple-darwin") sum=e5b587c7fe71a89ee3325745984ac412982d6c0e6ec8d4d5072fe579b38765cf ;;
  "dist aarch64-unknown-linux-gnu") sum=721ba4602df82b22bcbe2de615cd2f520b51e50d6faef5f74ddeb6b67cae5116 ;;
  "dist x86_64-apple-darwin") sum=81e53353e142ed4bd838be82abc59309cd580e67f8c61eebb4e932ef1982480d ;;
  "dist x86_64-unknown-linux-gnu") sum=214ab0f512b9cad7f26dd4804ecbb73ad898db6beaae48f0ce30baf3b9a763f6 ;;
  "rustup aarch64-unknown-linux-gnu") sum=62688ed6e38d7331725d3d7d6029811188350be85d74f07f6edf22929a8a9125 ;;
  "rustup x86_64-unknown-linux-gnu") sum=dd881cd289f588cae10e098b675fe77e2dc66cba7246a2ef2381f33a0f363c13 ;;
  *) echo "no pinned checksum for '$program' on '$triple'" >&2; exit 1 ;;
esac
case "$program" in
  dist) url=https://github.com/axodotdev/cargo-dist/releases/download/v$DIST/cargo-dist-$triple.tar.xz ;;
  rustup) url=https://static.rust-lang.org/rustup/archive/$RUSTUP/$triple/rustup-init ;;
esac

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
curl --proto '=https' --tlsv1.2 --retry 3 -LsSf -o "$work/download" "$url"
# macOS has shasum, and small Linux images have only sha256sum
if command -v sha256sum > /dev/null; then
  got=$(sha256sum < "$work/download")
else
  got=$(shasum -a 256 < "$work/download")
fi
if [ "${got%% *}" != "$sum" ]; then
  echo "SHA256 of $url is ${got%% *}, expected $sum" >&2
  exit 1
fi

bin=$HOME/.cargo/bin
case "$program" in
  dist)
    tar -xJf "$work/download" -C "$work" --strip-components=1
    mkdir -p "$bin"
    install -m 755 "$work/dist" "$bin/dist"
    ;;
  rustup)
    chmod +x "$work/download"
    # rustup-init reads its role from its own file name
    mv "$work/download" "$work/rustup-init"
    "$work/rustup-init" -y
    ;;
esac
if [ -n "${GITHUB_PATH:-}" ]; then echo "$bin" >> "$GITHUB_PATH"; fi
echo "installed $program for $triple in $bin"
