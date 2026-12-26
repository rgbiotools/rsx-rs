#!/usr/bin/env python3
"""Require a review when a maintenance exception or a locked crate changes."""

from pathlib import Path
import tomllib

ROOT = Path(__file__).resolve().parents[1]
LOCKS = ("Cargo.lock", "rsx-r/src/rust/Cargo.lock")
REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"

# Crate, workspace version, R package version. Each exception concerns
# maintenance only. A different advisory on the same crate must still fail.
REVIEWED = {
    "RUSTSEC-2026-0543": ("chrono", "0.4.44", "0.4.46"),
    "RUSTSEC-2025-0058": ("custom_derive", "0.1.7", "0.1.7"),
    "RUSTSEC-2024-0436": ("paste", "1.0.15", "1.0.15"),
}


def check(root: Path) -> None:
    policy = tomllib.loads((root / "deny.toml").read_text(encoding="utf-8"))
    entries = policy["advisories"]["ignore"]
    if any(
        not isinstance(item, dict) or not item.get("reason") or "id" not in item
        for item in entries
    ) or sorted(item["id"] for item in entries) != sorted(REVIEWED):
        raise SystemExit("Review the advisory IDs and reasons in deny.toml")
    for index, name in enumerate(LOCKS):
        locked = tomllib.loads((root / name).read_text(encoding="utf-8"))
        for advisory, (crate, *versions) in REVIEWED.items():
            found = [
                (package["version"], package.get("source"))
                for package in locked["package"]
                if package["name"] == crate
            ]
            expected = versions[index]
            if found != [(expected, REGISTRY)]:
                raise SystemExit(
                    f"{name} requires review of {advisory} for {crate}. "
                    f"Expected only {expected} from crates.io, found {found}"
                )


if __name__ == "__main__":
    check(ROOT)
