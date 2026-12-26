import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from benchmarks.thread_sweep import timed

from benchmarks.thread_sweep import changed_outputs, command_line, first_cores, main, read_csv, summarize


def run(threads, wall, sha="a", command="signif"):
    return {
        "program": "new",
        "dataset": "ayu",
        "command": command,
        "min_depth": "10",
        "threads": str(threads),
        "round": "1",
        "wall_seconds": str(wall),
        "user_seconds": "1",
        "system_seconds": "0",
        "max_rss_kb": "100",
        "output_sha256": sha,
    }


class ThreadSweepTests(unittest.TestCase):
    def test_summary_has_medians_and_speedups_in_order_of_threads(self):
        rows = [run(16, 1.0), run(2, 5.0), run(1, 9.0), run(1, 8.0), run(1, 30.0)]
        summary = summarize(rows)
        self.assertEqual([row["threads"] for row in summary], ["1", "2", "16"])
        self.assertEqual([row["wall_median"] for row in summary], ["9.0000", "5.0000", "1.0000"])
        self.assertEqual([row["speedup"] for row in summary], ["1.00", "1.80", "9.00"])
        self.assertEqual(summary[0]["runs"], "3")

    def test_an_output_that_depends_on_the_threads_is_reported(self):
        same = [run(1, 1.0), run(2, 1.0), run(1, 1.0, sha="b", command="freq")]
        self.assertEqual(changed_outputs(same), [])
        self.assertEqual(changed_outputs([*same, run(4, 1.0, sha="c")]), ["new ayu signif 10"])

    def test_only_the_commands_with_a_threshold_get_one(self):
        source, output, popmap = Path("t.tsv"), Path("o"), Path("p.tsv")
        depth = command_line("rsx", "depth", source, output, 4, 10, popmap, "M,F")
        self.assertEqual(depth, ["rsx", "depth", "-t", "t.tsv", "-o", "o", "-p", "p.tsv"])
        signif = command_line("rsx", "signif", source, output, 4, 10, popmap, "M,F")
        self.assertEqual(signif[-6:], ["-d", "10", "-p", "p.tsv", "-G", "M,F"])
        process = command_line("rsx", "process", source, output, 4, 1)
        self.assertEqual(process[-4:], ["-T", "4", "-d", "1"])

    def test_a_sweep_runs_every_case_and_fails_when_the_bytes_change(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            table = root / "table.tsv"
            table.write_text("id\tsequence\tx\n")
            for body, status in (("echo same", 0), ("echo $RAYON_NUM_THREADS", 1)):
                program = root / "rsx"
                program.write_text(f'#!/bin/sh\nwhile [ "$1" != -o ]; do shift; done\n{body} > "$2"\n')
                program.chmod(program.stat().st_mode | stat.S_IXUSR)
                raw, summary = root / f"raw{status}.csv", root / f"summary{status}.csv"
                argv = ["--program", f"new={program}", "--dataset", "x", "--table", str(table)]
                argv += ["--popmap", str(table), "--commands", "freq,depth", "--threads", "1,2", "--rounds", "2"]
                argv += ["--workdir", tmp, "--raw", str(raw), "--summary", str(summary)]
                self.assertEqual(main(argv), status)
                self.assertEqual(len(read_csv(raw)), 8)
                self.assertEqual(len(read_csv(summary)), 4)

    def test_a_pinned_run_has_one_core_for_each_thread(self):
        self.assertEqual(first_cores(2, {9, 4, 7}), {4, 7})
        with self.assertRaises(ValueError):
            first_cores(4, {9, 4, 7})

    def test_pinned_worker_observes_the_actual_allocation(self):
        cores = first_cores(2, os.sched_getaffinity(0))
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"OMP_NUM_THREADS": "1"}):
            report = Path(tmp) / "worker"
            probe = (
                "import os, sys\n"
                "from pathlib import Path\n"
                "Path(sys.argv[1]).write_text(str((sorted(os.sched_getaffinity(0)), "
                "os.getenv('RAYON_NUM_THREADS'), os.getenv('OMP_NUM_THREADS'))))"
            )
            timed([sys.executable, "-c", probe, str(report)], 2, cores)
            self.assertEqual(report.read_text(), str((sorted(cores), "2", None)))
            self.assertEqual(os.environ["OMP_NUM_THREADS"], "1")

    def test_empty_or_mismatched_core_sets_cannot_run_unpinned(self):
        for n in (0, -1):
            with self.assertRaisesRegex(ValueError, "at least one thread"):
                first_cores(n, {1, 2})
        with self.assertRaisesRegex(ValueError, "one core per thread"):
            timed(["unused"], 2, {1})

    def test_warm_runs_are_not_in_the_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            table, calls, program = root / "table.tsv", root / "calls", root / "rsx"
            table.write_text("id\tsequence\tx\n")
            program.write_text(
                f'#!/bin/sh\nnproc >> {calls}\nwhile [ "$1" != -o ]; do shift; done\necho same > "$2"\n'
            )
            program.chmod(program.stat().st_mode | stat.S_IXUSR)
            argv = ["--program", f"new={program}", "--dataset", "x", "--table", str(table)]
            argv += ["--popmap", str(table), "--commands", "freq", "--threads", "1,2", "--rounds", "2"]
            argv += ["--workdir", tmp, "--raw", str(root / "raw.csv"), "--summary", str(root / "summary.csv")]
            self.assertEqual(main([*argv, "--pin", "--warm"]), 0)
            self.assertEqual(len(read_csv(root / "raw.csv")), 4)
            # Two runs for each measured one, on as many cores as threads
            self.assertEqual(calls.read_text().split(), ["1", "1", "2", "2"] * 2)


if __name__ == "__main__":
    unittest.main()
