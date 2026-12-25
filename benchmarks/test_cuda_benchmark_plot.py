import csv
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from benchmarks.plot_cuda_benchmarks import (
    COVERAGE_FILES,
    RESULTS,
    load_benchmark,
    render_plots,
    speedup_plot,
    stages_plot,
    summarize_benchmark,
    timing_plot,
)

A100 = "NVIDIA A100-PCIE-40GB"


class CudaBenchmarkPlotTests(unittest.TestCase):
    def test_repeated_headers_and_repetitions_are_summarized(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cuda.csv"
            header = (
                "markers,cpu_total_s,cuda_setup_s,cuda_h2d_s,cuda_kernel_s,cuda_d2h_s,"
                "cuda_total_s,h2d_bytes,d2h_bytes,h2d_gb_s,d2h_gb_s,kernel_speedup,"
                "total_speedup,output_buffer_reused,max_abs_error,device\n"
            )
            path.write_text(
                " WARN cache was redirected for this run\n"
                + "# repetition=1\n"
                + header
                + "100000,0.10,0.01,0.002,0.005,0.002,0.02,800000,800000,1,1,20,5,1,1e-16,A100\n"
                + "# repetition=2\n"
                + header
                + "100000,0.12,0.01,0.002,0.004,0.002,0.01,800000,800000,1,1,30,12,1,2e-16,A100\n"
            )

            raw = load_benchmark(path)
            summary = summarize_benchmark(raw)

        self.assertEqual(len(raw), 2)
        self.assertEqual(len(summary), 1)
        self.assertEqual(summary.iloc[0]["markers"], 100000)
        self.assertAlmostEqual(summary.iloc[0]["cpu_s"], 0.11)
        self.assertAlmostEqual(summary.iloc[0]["kernel_speedup"], 0.11 / 0.0045)
        self.assertAlmostEqual(summary.iloc[0]["total_speedup"], 0.11 / 0.015)
        self.assertEqual(summary.iloc[0]["repetitions"], 2)
        self.assertEqual(summary.iloc[0]["device"], "A100")

    def test_numerical_disagreement_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cuda.csv"
            path.write_text(
                "markers,cpu_total_s,cuda_setup_s,cuda_h2d_s,cuda_kernel_s,cuda_d2h_s,"
                "cuda_total_s,h2d_bytes,d2h_bytes,h2d_gb_s,d2h_gb_s,kernel_speedup,"
                "total_speedup,output_buffer_reused,max_abs_error,device\n"
                "100,0.1,0.01,0.01,0.01,0.01,0.04,800,800,1,1,10,2.5,1,3e-15,A100\n"
            )

            with self.assertRaisesRegex(ValueError, "numerical agreement"):
                summarize_benchmark(load_benchmark(path))

    def test_a_relative_difference_of_a_coverage_file_is_rejected(self):
        header, row = COVERAGE_FILES[0].read_text().splitlines()[:2]
        fields = dict(zip(header.split(","), row.split(","), strict=True))
        fields |= {"kernel": "BayesFactor", "max_abs_diff": "1e-3"}
        for relative, agrees in [("1e-13", True), ("1e-11", False)]:
            fields["max_rel_diff"] = relative
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "cuda.csv"
                path.write_text(header + "\n" + ",".join(fields.values()) + "\n")
                frame = load_benchmark(path)
            if agrees:
                self.assertEqual(len(summarize_benchmark(frame)), 1)
            else:
                with self.assertRaisesRegex(ValueError, "numerical agreement"):
                    summarize_benchmark(frame)

    def test_the_time_of_the_commands_does_not_change_the_speedup(self):
        header = COVERAGE_FILES[0].read_text().splitlines()[0]
        rows = COVERAGE_FILES[0].read_text().splitlines()[1:6]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cuda.csv"
            path.write_text(
                header.replace("cpu_s,", "cpu_s,cpu_rsx_s,")
                + "\n"
                + "".join(
                    ",".join([*row.split(",")[:6], f"{number}e-6", *row.split(",")[6:]])
                    + "\n"
                    for number, row in enumerate(rows, start=1)
                )
            )
            measured = summarize_benchmark(load_benchmark(path))
        published = summarize_benchmark(load_benchmark(COVERAGE_FILES[0]))
        self.assertEqual(measured["cpu_rsx_s"].item(), 3.0e-6)
        self.assertTrue(published["cpu_rsx_s"].isna().all())
        first = published[
            (published["kernel"] == "ChiSquared") & (published["markers"] == 1000)
        ]
        self.assertEqual(
            measured["total_speedup"].item(), first["total_speedup"].item()
        )


class CoverageFigureTests(unittest.TestCase):
    """The figures of the manual against the medians that were published."""

    @classmethod
    def setUpClass(cls):
        frames = [load_benchmark(path) for path in COVERAGE_FILES]
        cls.rows = sum(len(frame) for frame in frames)
        cls.summary = summarize_benchmark(pd.concat(frames, ignore_index=True))
        with (RESULTS / "cuda_coverage_summary.tsv").open(newline="") as handle:
            cls.published = {
                (row["device"], row["kernel"], int(row["markers"])): row
                for row in csv.DictReader(handle, delimiter="\t")
            }

    def assert_printed(self, value, printed):
        """The value rounds to the printed number, whose last digit sets the tolerance."""
        digits = len(printed.partition(".")[2])
        self.assertAlmostEqual(value, float(printed), delta=0.501 * 10.0**-digits)

    def test_every_median_is_the_published_one(self):
        self.assertEqual(self.rows, 360)
        self.assertEqual(len(self.summary), len(self.published))
        for row in self.summary.to_dict("records"):
            published = self.published[row["device"], row["kernel"], row["markers"]]
            self.assertEqual(row["repetitions"], int(published["repetitions"]))
            self.assert_printed(row["cpu_s"], published["cpu_median_s"])
            self.assert_printed(row["cuda_total_s"], published["cuda_median_s"])
            self.assert_printed(row["total_speedup"], published["total_speedup"])
            if row["kernel"] != "Gram":
                self.assert_printed(
                    row["cuda_kernel_s"], published["cuda_kernel_median_s"]
                )
                self.assert_printed(row["kernel_speedup"], published["kernel_speedup"])

    def test_plotted_speedups_are_the_published_ones(self):
        points = speedup_plot(self.summary).data
        kernels = {
            "Chi-squared test": "ChiSquared",
            "G-test": "GTest",
            "Fisher exact test": "Fisher",
            "Bayes factor and posterior": "Posterior",
            "Products for the PCA": "Gram",
        }
        devices = {"A100": A100, "RTX 5070": "NVIDIA GeForce RTX 5070"}
        # Both devices, five calculations; six batches of each and five of the products
        self.assertEqual(len(points), 2 * (4 * 6 + 5))
        for row in points.to_dict("records"):
            key = (devices[row["device"]], kernels[row["kernel"]], row["markers"])
            self.assert_printed(
                row["total_speedup"], self.published[key]["total_speedup"]
            )
        a100 = points[
            (points["device"] == "A100")
            & (points["kernel"] == "Chi-squared test")
            & (points["markers"] == 100_000)
        ]
        self.assertEqual(f"{a100['total_speedup'].item():.2f}", "15.10")

    def test_plotted_times_are_the_published_ones(self):
        points = timing_plot(self.summary).data
        self.assertEqual(len(points), 2 * 2 * 6)
        largest = points[
            (points["device"] == "A100") & (points["markers"] == 50_000_000)
        ]
        cpu, gpu = largest.sort_values("call")["milliseconds"]
        published = self.published[A100, "ChiSquared", 50_000_000]
        self.assert_printed(cpu / 1000.0, published["cpu_median_s"])
        self.assert_printed(gpu / 1000.0, published["cuda_median_s"])

    def test_stages_add_up_to_the_call(self):
        points = stages_plot(self.summary).data
        self.assertEqual(len(points), 2 * 4 * 3)
        stage = points[
            (points["device"] == "A100") & (points["markers"] == 50_000_000)
        ].set_index("stage")["seconds"]
        self.assert_printed(1000.0 * stage["Calculate"], "2.407")
        copies = stage["Copy to the GPU"] + stage["Copy back"]
        self.assert_printed(1000.0 * copies, "66.3")
        total = float(self.published[A100, "ChiSquared", 50_000_000]["cuda_median_s"])
        self.assertAlmostEqual(stage.sum() / total, 1.0, delta=0.01)

    def test_every_figure_is_written(self):
        with tempfile.TemporaryDirectory() as tmp:
            render_plots(self.summary, Path(tmp))
            names = {path.name for path in Path(tmp).iterdir()}
        stems = ["cuda_speedup", "cuda_stages", "cuda_timing"]
        self.assertEqual(names, {f"{s}.{e}" for s in stems for e in ["svg", "pdf"]})


if __name__ == "__main__":
    unittest.main()
