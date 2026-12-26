#!/usr/bin/env python3
"""Time rsx at several numbers of threads and check that its output stays the same.

Every run is a process of its own. The rounds go over all programs, commands and
numbers of threads before the next round starts, so that a slow minute of the
machine does not fall on one case only. The raw file has one row for each run, the
summary has the median, the smallest and the largest wall time of each case.

A core that was idle runs slower for a while, which can add half to the time of a
short command at one thread. With --pin a run stays on the first cores that the script
may use, one for each thread, and with --warm the same run goes first without a
measurement.

The script ends with status 1 when a program writes other bytes at another number
of threads or in another round.

    python benchmarks/thread_sweep.py --program new=target/release/rsx \\
        --dataset ayu --table markers.tsv --popmap popmap.tsv --groups male,female \\
        --raw raw.csv --summary summary.csv

    python benchmarks/thread_sweep.py --program new=target/release/rsx \\
        --dataset ayu --reads reads/ --raw raw.csv --summary summary.csv
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

RAW_COLUMNS = [
    "program",
    "dataset",
    "command",
    "min_depth",
    "threads",
    "round",
    "wall_seconds",
    "user_seconds",
    "system_seconds",
    "max_rss_kb",
    "output_sha256",
]
CASE_COLUMNS = ["program", "dataset", "command", "min_depth", "threads"]
SUMMARY_COLUMNS = [
    *CASE_COLUMNS,
    "runs",
    "wall_median",
    "wall_min",
    "wall_max",
    "user_median",
    "system_median",
    "max_rss_kb_median",
    "speedup",
    "output_sha256",
]
TABLE_COMMANDS = ("signif", "distrib", "freq", "depth")


def command_line(
    program: str,
    command: str,
    source: Path,
    output: Path,
    threads: int,
    min_depth: int,
    popmap: Path | None = None,
    groups: str | None = None,
) -> list[str]:
    """Arguments of one run. The table commands take their threads from the environment."""
    if command == "process":
        return [program, command, "-i", str(source), "-o", str(output), "-T", str(threads), "-d", str(min_depth)]
    args = [program, command, "-t", str(source), "-o", str(output)]
    if command != "depth":
        args += ["-d", str(min_depth)]
    if command != "freq":
        args += ["-p", str(popmap)]
    if command in ("signif", "distrib") and groups:
        args += ["-G", groups]
    return args


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(1 << 22):
            digest.update(block)
    return digest.hexdigest()


def first_cores(threads: int, allowed: set[int]) -> set[int]:
    """One core for each thread, the lowest ones that are allowed."""
    if threads < 1:
        raise ValueError("a pinned run needs at least one thread")
    if len(allowed) < threads:
        raise ValueError(f"{threads} threads need as many cores, and {len(allowed)} are allowed")
    return set(sorted(allowed)[:threads])


def timed(args: list[str], threads: int, cores: set[int] | None = None) -> dict[str, str]:
    """Run one process and return its times and its largest resident memory."""
    env = os.environ | {"RAYON_NUM_THREADS": str(threads), "RSX_NO_CITE": "1"}
    if cores is not None:
        if len(cores) != threads or threads < 1:
            raise ValueError("a pinned run needs one core per thread")
        # A fixed OpenMP team size can mask the CPU affinity that nproc
        # reports. Let the pinned child discover its own core count.
        env.pop("OMP_NUM_THREADS", None)
    with tempfile.TemporaryFile() as log:
        start = time.perf_counter()
        child = subprocess.Popen(
            args,
            env=env,
            stdout=log,
            stderr=log,
            preexec_fn=(lambda: os.sched_setaffinity(0, cores)) if cores else None,
        )
        _, status, usage = os.wait4(child.pid, 0)
        wall = time.perf_counter() - start
        child.returncode = os.waitstatus_to_exitcode(status)
        if child.returncode != 0:
            log.seek(0)
            message = log.read().decode(errors="replace")[-2000:]
            raise RuntimeError(f"{' '.join(args)} ended with {child.returncode}\n{message}")
    return {
        "wall_seconds": f"{wall:.4f}",
        "user_seconds": f"{usage.ru_utime:.3f}",
        "system_seconds": f"{usage.ru_stime:.3f}",
        "max_rss_kb": str(usage.ru_maxrss),
    }


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """One row for each case. The speed-up is against the fewest threads of the same case."""
    cases: dict[tuple[str, ...], list[dict[str, str]]] = {}
    for row in rows:
        cases.setdefault(tuple(row[column] for column in CASE_COLUMNS), []).append(row)
    base: dict[tuple[str, ...], float] = {}
    summary = []
    for case in sorted(cases, key=lambda case: (*case[:-1], int(case[-1]))):
        runs = cases[case]
        wall = [float(run["wall_seconds"]) for run in runs]
        median = statistics.median(wall)
        summary.append(
            dict(zip(CASE_COLUMNS, case))
            | {
                "runs": str(len(runs)),
                "wall_median": f"{median:.4f}",
                "wall_min": f"{min(wall):.4f}",
                "wall_max": f"{max(wall):.4f}",
                "user_median": f"{statistics.median(float(run['user_seconds']) for run in runs):.3f}",
                "system_median": f"{statistics.median(float(run['system_seconds']) for run in runs):.3f}",
                "max_rss_kb_median": f"{statistics.median(int(run['max_rss_kb']) for run in runs):.0f}",
                "speedup": f"{base.setdefault(case[:-1], median) / median:.2f}",
                "output_sha256": " ".join(sorted({run["output_sha256"] for run in runs})),
            }
        )
    return summary


def changed_outputs(rows: list[dict[str, str]]) -> list[str]:
    """Cases whose bytes are not the same at every number of threads and in every round."""
    outputs: dict[tuple[str, ...], set[str]] = {}
    for row in rows:
        outputs.setdefault(tuple(row[column] for column in CASE_COLUMNS[:-1]), set()).add(row["output_sha256"])
    return [" ".join(case) for case, hashes in sorted(outputs.items()) if len(hashes) > 1]


def write_csv(path: Path, columns: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--program", action="append", required=True, metavar="NAME=PATH", help="repeat to compare")
    parser.add_argument("--dataset", required=True, help="name for the rows")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--table", type=Path, help="time the table commands on this table")
    source.add_argument("--reads", type=Path, help="time process on this folder of reads")
    parser.add_argument("--popmap", type=Path)
    parser.add_argument("--groups", help="for signif and distrib, such as male,female")
    parser.add_argument("--commands", default=",".join(TABLE_COMMANDS), help="table commands to time")
    parser.add_argument("--min-depth", type=int, default=None, help="default: 10 for tables, 1 for process")
    parser.add_argument("--threads", default="1,2,4,8,16")
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--pin", action="store_true", help="keep each run on one core for each thread")
    parser.add_argument("--warm", action="store_true", help="run each case once more, not measured, before it")
    parser.add_argument("--workdir", type=Path, help="folder for the outputs, on a local disk")
    parser.add_argument("--raw", type=Path, required=True, help="CSV of all runs; rows of other runs are kept")
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.table and not args.popmap:
        parser.error("--table needs --popmap")
    args.programs = [tuple(program.split("=", 1)) for program in args.program]
    if any(len(program) != 2 for program in args.programs):
        parser.error("--program takes NAME=PATH")
    args.threads = [int(threads) for threads in args.threads.split(",")]
    if min(args.threads) < 1 or args.rounds < 1:
        parser.error("threads and rounds must be positive")
    args.commands = ["process"] if args.reads else args.commands.split(",")
    if args.min_depth is None:
        args.min_depth = 1 if args.reads else 10
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.table:
        # The first run would otherwise pay for the disk.
        sha256(args.table)
    rows = read_csv(args.raw)
    with tempfile.TemporaryDirectory(dir=args.workdir) as tmp:
        output = Path(tmp) / "output"
        for round_ in range(1, args.rounds + 1):
            for threads in args.threads:
                for command in args.commands:
                    for name, program in args.programs:
                        # `depth` has no threshold of its own.
                        depth = "" if command == "depth" else str(args.min_depth)
                        line = command_line(
                            program,
                            command,
                            args.reads or args.table,
                            output,
                            threads,
                            args.min_depth,
                            args.popmap,
                            args.groups,
                        )
                        row = {
                            "program": name,
                            "dataset": args.dataset,
                            "command": command,
                            "min_depth": depth,
                            "threads": str(threads),
                            "round": str(round_),
                        }
                        cores = first_cores(threads, os.sched_getaffinity(0)) if args.pin else None
                        if args.warm:
                            timed(line, threads, cores)
                        row |= timed(line, threads, cores)
                        row["output_sha256"] = sha256(output)
                        output.unlink()
                        rows.append(row)
                        print(" ".join(row.values()), flush=True)
                        write_csv(args.raw, RAW_COLUMNS, rows)
    write_csv(args.summary, SUMMARY_COLUMNS, summarize(rows))
    changed = changed_outputs(rows)
    for case in changed:
        print(f"the output of {case} changes between runs", file=sys.stderr)
    return 1 if changed else 0


if __name__ == "__main__":
    sys.exit(main())
