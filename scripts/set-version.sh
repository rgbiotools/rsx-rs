#!/usr/bin/env bash
# Write a new version into every file that carries it.   scripts/set-version.sh X.Y.Z
#
# Changelog, news and feed are text and stay as they are. A file in which the expected
# line is missing or stands twice stops the script before anything is written.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
python3 - "${1:?usage: scripts/set-version.sh X.Y.Z}" <<'PY'
import datetime
import re
import sys
from pathlib import Path

version = sys.argv[1].removeprefix("v")
if not re.fullmatch(r"\d+\.\d+\.\d+", version):
    sys.exit(f"not a version: {version}")
major, minor, patch = version.split(".")
today = datetime.date.today().isoformat()
number = r"\d+\.\d+\.\d+"

# File, pattern with the old value between two groups, new value, how often it occurs
places = [
    ("Cargo.toml", rf'(?m)^(version = "){number}(")', version, 1),
    ("pixi.toml", rf'(?m)^(version = "){number}(")', version, 1),
    ("rsx-cli/Cargo.toml", rf'(?m)^(version = "){number}(")', version, 1),
    ("rsx-cli/Cargo.toml", rf'(path = "\.\./rsxcore", version = "){number}(")', version, 1),
    ("rsx-python/pyproject.toml", rf'(?m)^(version = "){number}(")', version, 1),
    ("codemeta.json", rf'("version": "){number}(")', version, 1),
    ("README.md", rf"(The published binary is ){number}(\.)", version, 1),
    ("README.md", rf"(software archive \(v){number}(\))", version, 1),
    ("docs/source/conf.py", rf'(?m)^(release = "){number}(")', version, 1),
]
for package in ("rsxcore", "rsx-cli", "pyrsx"):
    places.append(("Cargo.lock", rf'(name = "{package}"\nversion = "){number}(")', version, 1))
places.append(
    ("rsx-r/src/rust/Cargo.lock", rf'(name = "rsxcore"\nversion = "){number}(")', version, 1)
)
for name in ("CITATION.cff", "rsx-cli/CITATION.cff"):
    places.append((name, rf'(?m)^(version: "){number}(")', version, 1))
    places.append((name, r"(?m)^(date-released: )\S+()", today, 1))
for name in ("rsxcore/include/rsx.h", "rsx-r/src/rsx.h"):
    places.append((name, rf'(#define RSX_VERSION "){number}(")', version, 1))
    for part, value in (("MAJOR", major), ("MINOR", minor), ("PATCH", patch)):
        places.append((name, rf"(#define RSX_VERSION_{part} )\d+()", value, 1))

texts: dict[str, str] = {}
for name, pattern, value, expected in places:
    text = texts.get(name) or Path(name).read_text(encoding="utf-8")
    text, count = re.subn(pattern, rf"\g<1>{value}\g<2>", text)
    if count != expected:
        sys.exit(f"{name}: {count} places for {pattern}, expected {expected}")
    texts[name] = text
for name, text in texts.items():
    if text != Path(name).read_text(encoding="utf-8"):
        Path(name).write_text(text, encoding="utf-8")
        print(name)
PY
