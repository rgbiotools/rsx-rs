#!/usr/bin/env python3
"""Share of the samples of `perf` in each function of rsx, inlined functions included.

The release program inlines the scanners into the loop over the lines, so a plain
report shows one function. This script asks addr2line for the source line of each
address and looks up in the source which function the line belongs to. A sample in
the standard library, in another crate or in the C library goes to the nearest
caller in rsx, or to itself when --own names it.

Build with CARGO_PROFILE_RELEASE_DEBUG=line-tables-only and
RUSTFLAGS="-C force-frame-pointers=yes", then:

    setarch -R perf record -F 1499 -e cycles:u --call-graph fp -o rsx.data rsx freq ...
    perf script -i rsx.data -F ip,sym,dso | python scripts/perf/sample_shares.py rsx

Run it at the commit of the program, or name a tree of that commit with --source.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
from pathlib import Path

# Load address of a position-independent program when the addresses are not random.
BASE = 0x555555554000
OUR_FILE = re.compile(r"/((?:rsxcore|rsx-cli)/src/.*\.rs)$")
OTHER_CRATE = re.compile(r"/registry/src/[^/]+/(.+?)-\d[^/]*/")
FUNCTION = re.compile(r"^\s*(?:pub(?:\([^)]*\))? )?(?:const )?(?:unsafe )?fn (\w+)")

Chain = tuple[tuple[int, str, str], ...]


def read_samples(lines) -> Counter[Chain]:
    """Call chains from the innermost function outwards, with their number of samples."""
    chains: Counter[Chain] = Counter()
    chain: list[tuple[int, str, str]] = []
    for line in [*lines, ""]:
        fields = line.split(None, 1)
        if fields:
            symbol, _, dso = fields[1].rstrip().rpartition(" (")
            chain.append((int(fields[0], 16), symbol, dso.rstrip(")")))
        elif chain:
            chains[tuple(chain)] += 1
            chain = []
    return chains


def source_lines(program: Path, addresses: set[int]) -> dict[int, list[tuple[str, int]]]:
    """File and line at each address, from the innermost inlined function outwards."""
    text = subprocess.run(
        ["addr2line", "-a", "-i", "-e", str(program)],
        input="\n".join(hex(address) for address in sorted(addresses)),
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    found: dict[int, list[tuple[str, int]]] = {}
    places: list[tuple[str, int]] = []
    for line in text.splitlines():
        if re.fullmatch(r"0x[0-9a-f]+", line):
            places = found.setdefault(int(line, 16), [])
        elif match := re.match(r"(.*):(\d+)", line):
            places.append((match[1], int(match[2])))
    return found


@lru_cache
def functions_of(path: Path) -> tuple[list[int], list[str]]:
    """First lines and names of the functions of a source file."""
    found = [
        (number, match[1])
        for number, text in enumerate(path.read_text().splitlines(), 1)
        if (match := FUNCTION.match(text))
    ]
    return [number for number, _ in found], [name for _, name in found]


def name_of(source: Path, file: str, line: int) -> tuple[str, bool]:
    """Name of the code at a line, and whether it belongs to rsx."""
    if ours := OUR_FILE.search(file):
        first_lines, names = functions_of(source / ours[1])
        index = bisect_right(first_lines, line) - 1
        module = ours[1].partition("/src/")[2]
        return f"{module}: {names[index] if index >= 0 else '?'}", True
    other = OTHER_CRATE.search(file)
    return f"crate {other[1]}" if other else "standard library", False


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("program", type=Path)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--own", default="$^", help="regex of crates and symbols that count for themselves")
    parser.add_argument("--least", type=float, default=0.5, help="smallest share in percent to print")
    args = parser.parse_args()

    chains = read_samples(sys.stdin)
    # The address of a caller is the one after its call.
    places = source_lines(
        args.program,
        {
            address - BASE - (depth > 0)
            for chain in chains
            for depth, (address, _, dso) in enumerate(chain)
            if Path(dso).name == args.program.name
        },
    )
    shares: Counter[str] = Counter()
    for chain, samples in chains.items():
        frames: list[tuple[str, bool]] = []
        for depth, (address, symbol, dso) in enumerate(chain):
            if Path(dso).name == args.program.name:
                at = places.get(address - BASE - (depth > 0), [])
                frames.extend(name_of(args.source, file, line) for file, line in at)
            else:
                frames.append((symbol, False))
        part = next((name for name, ours in frames if ours or re.search(args.own, name)), None)
        shares[part or "outside rsx"] += samples

    total = sum(shares.values())
    print(f"samples\t{total}")
    small = 0
    for part, samples in shares.most_common():
        if 100 * samples / total < args.least:
            small += samples
        else:
            print(f"{part}\t{samples}\t{100 * samples / total:.1f}%")
    print(f"all others\t{small}\t{100 * small / total:.1f}%")


if __name__ == "__main__":
    main()
