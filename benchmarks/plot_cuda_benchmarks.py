#!/usr/bin/env python3
"""Reduce repeated CPU and CUDA measurements to medians and draw them.

The input is the raw output of the examples ``benchmark_cuda_coverage`` and
``benchmark_compute_backends``, one row for each repetition. A speedup is the
median CPU time divided by the median CUDA time of the same batch. The CPU time
``cpu_s`` is that of one core that works out every marker anew. The commands look
up counts that they have seen before; ``cpu_rsx_s`` is their time, and it goes into
the table of medians when the input has it.
"""

from __future__ import annotations

import argparse
import csv
import io
from pathlib import Path

import matplotlib as mpl
import pandas as pd
from plotnine import (
    aes,
    element_blank,
    element_line,
    element_rect,
    element_text,
    expand_limits,
    facet_wrap,
    geom_col,
    geom_hline,
    geom_line,
    geom_point,
    geom_text,
    ggplot,
    labs,
    position_stack,
    scale_color_manual,
    scale_fill_manual,
    scale_x_log10,
    scale_y_log10,
    theme,
    theme_minimal,
)

RESULTS = Path(__file__).parent / "results"
COVERAGE_FILES = [
    RESULTS / "cuda_coverage_a100.csv",
    RESULTS / "cuda_coverage_rtx5070.csv",
]

# Column names of benchmark_compute_backends, which measures chi-squared only
RENAMED = {"cpu_total_s": "cpu_s", "max_abs_error": "max_abs_diff"}
TIMES = ["cpu_s", "cuda_h2d_s", "cuda_kernel_s", "cuda_d2h_s", "cuda_total_s"]
BYTES = ["h2d_bytes", "d2h_bytes"]
OPTIONAL_TIME = "cpu_rsx_s"
KEYS = ["device", "kernel", "markers"]

# A sum over many tables and an unbounded ratio are compared relative to their size, every
# other value by its absolute difference.
RELATIVE_KERNELS = {"Fisher", "BayesFactor"}
MAX_ABSOLUTE = 2.0e-15
MAX_RELATIVE = 1.0e-12

DEVICES = {
    "NVIDIA A100-PCIE-40GB": "A100",
    "NVIDIA GeForce RTX 5070": "RTX 5070",
}
# The Bayes factor and the posterior come from one call and share its times.
PANELS = {
    "ChiSquared": "Chi-squared test",
    "GTest": "G-test",
    "Fisher": "Fisher exact test",
    "Posterior": "Bayes factor and posterior",
    "Gram": "Products for the PCA",
}
STAGES = {
    "cuda_h2d_s": "Copy to the GPU",
    "cuda_kernel_s": "Calculate",
    "cuda_d2h_s": "Copy back",
}
BLUE, ORANGE, GREEN = "#0072B2", "#D55E00", "#009E73"
DEVICE_COLORS = {"A100": BLUE, "RTX 5070": ORANGE}
CALL_COLORS = {"CPU, one core": ORANGE, "GPU, whole call": BLUE}
STAGE_COLORS = dict(zip(STAGES.values(), [BLUE, ORANGE, GREEN]))


def load_benchmark(path: Path) -> pd.DataFrame:
    """Read the rows of one raw file, which may repeat its header and hold log lines."""
    header: list[str] | None = None
    lines = []
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split(",")
            if "markers" in fields and "cuda_total_s" in fields:
                if header is None:
                    header = fields
                    lines.append(line)
                continue
            if header is None or line.startswith("#") or len(fields) != len(header):
                continue
            if fields[header.index("markers")].isdigit():
                lines.append(line)
    if header is None:
        raise ValueError(f"{path} does not contain a CUDA benchmark header")
    frame = pd.DataFrame(
        list(csv.DictReader(io.StringIO("".join(lines)))), columns=header
    )
    frame = frame.rename(columns=RENAMED)
    if "kernel" not in frame:
        frame["kernel"] = "ChiSquared"
    if "max_rel_diff" not in frame:
        frame["max_rel_diff"] = float("nan")
    if OPTIONAL_TIME not in frame:
        frame[OPTIONAL_TIME] = float("nan")
    numbers = [*TIMES, OPTIONAL_TIME, *BYTES, "max_abs_diff", "max_rel_diff"]
    for column in ["markers", *numbers]:
        frame[column] = pd.to_numeric(frame[column], errors="raise")
    return frame


def summarize_benchmark(frame: pd.DataFrame) -> pd.DataFrame:
    """Medians over the repetitions of each batch, and the speedups from these medians."""
    if frame.empty:
        raise ValueError("CUDA benchmark contains no measurements")
    relative = frame["kernel"].isin(RELATIVE_KERNELS)
    agrees = (relative & (frame["max_rel_diff"] <= MAX_RELATIVE)) | (
        ~relative & (frame["max_abs_diff"] <= MAX_ABSOLUTE)
    )
    if not agrees.all():
        raise ValueError("CUDA benchmark failed CPU/GPU numerical agreement")
    groups = frame.groupby(KEYS)
    summary = groups[[*TIMES, OPTIONAL_TIME, *BYTES]].median()
    summary["max_abs_diff"] = groups["max_abs_diff"].max()
    summary["max_rel_diff"] = groups["max_rel_diff"].max()
    summary["repetitions"] = groups.size()
    # The products for the PCA are timed as a whole, without their stages.
    staged = summary["cuda_kernel_s"].where(summary["cuda_kernel_s"] > 0)
    summary["kernel_speedup"] = summary["cpu_s"] / staged
    summary["total_speedup"] = summary["cpu_s"] / summary["cuda_total_s"]
    return summary.reset_index()


def categories(frame: pd.DataFrame, column: str, names: dict[str, str]) -> pd.DataFrame:
    """Replace the values of a column by their names, in the order of the names."""
    known = frame[frame[column].isin(names)].copy()
    known[column] = pd.Categorical(known[column].map(names), list(names.values()))
    return known


def short_devices(summary: pd.DataFrame) -> pd.DataFrame:
    names = {name: DEVICES.get(name, name) for name in summary["device"].unique()}
    order = [name for name in DEVICES if name in names]
    names = {
        name: names[name] for name in [*order, *(n for n in names if n not in order)]
    }
    return categories(summary, "device", names)


def count_label(markers: int) -> str:
    if markers >= 1_000_000:
        return f"{markers // 1_000_000} million"
    return f"{markers:,}"


def count_breaks(values: list[float]) -> list[str]:
    return [
        f"{value / 1e6:g}M" if value >= 1e6 else f"{value / 1e3:g}K" for value in values
    ]


def look(size: tuple[float, float]) -> theme:
    return theme_minimal() + theme(
        figure_size=size,
        legend_position="top",
        legend_title=element_blank(),
        panel_background=element_rect(fill="white", color="white"),
        plot_background=element_rect(fill="white", color="white"),
        panel_grid_minor=element_blank(),
        panel_grid_major=element_line(color="#E6E6E6", size=0.4),
        strip_text=element_text(face="bold"),
        plot_title=element_text(face="bold"),
    )


def speedup_plot(summary: pd.DataFrame) -> ggplot:
    """CPU time over the time of the whole GPU call, for every calculation."""
    points = categories(short_devices(summary), "kernel", PANELS)
    points = points[["device", "kernel", "markers", "total_speedup"]]
    ends = (
        points.sort_values("markers")
        .groupby(["device", "kernel"], observed=True)
        .tail(1)
    )
    ends = ends.assign(label=[f"{value:.0f}x" for value in ends["total_speedup"]])
    return (
        ggplot(points, aes("markers", "total_speedup", color="device"))
        + geom_hline(yintercept=1.0, linetype="dashed", color="#666666")
        + geom_line(size=0.9)
        + geom_point(size=2.2)
        + geom_text(
            aes(label="label"),
            data=ends,
            color="#333333",
            size=8,
            ha="left",
            nudge_x=0.13,
            show_legend=False,
        )
        + facet_wrap("kernel", ncol=3)
        + scale_x_log10(breaks=[1e3, 1e5, 1e7], labels=count_breaks)
        + scale_y_log10(
            breaks=[1, 10, 100, 1000], labels=lambda v: [f"{x:g}x" for x in v]
        )
        + expand_limits(x=4.0e8, y=1000)
        + scale_color_manual(values=DEVICE_COLORS)
        + labs(
            x="Markers in the batch",
            y="Speedup over one CPU core",
            title="A GPU call gains with the size of the batch and the cost of the test",
            subtitle="The CPU works out every marker anew. Dashed: as fast as the CPU",
        )
        + look((8.6, 5.6))
    )


def timing_plot(summary: pd.DataFrame) -> ggplot:
    """Elapsed time of the chi-squared batch on the CPU and as a GPU call."""
    chi_squared = short_devices(summary[summary["kernel"] == "ChiSquared"])
    points = chi_squared.melt(
        id_vars=["device", "markers"],
        value_vars=["cpu_s", "cuda_total_s"],
        var_name="call",
        value_name="seconds",
    )
    points = categories(
        points, "call", dict(zip(["cpu_s", "cuda_total_s"], CALL_COLORS, strict=True))
    )
    points["milliseconds"] = 1000.0 * points["seconds"]
    ends = points[points["markers"] == points["markers"].max()]
    ends = ends.assign(label=[f"{value:,.0f} ms" for value in ends["milliseconds"]])
    return (
        ggplot(points, aes("markers", "milliseconds", color="call"))
        + geom_line(size=0.9)
        + geom_point(size=2.2)
        + geom_text(
            aes(label="label"),
            data=ends,
            color="#333333",
            size=8,
            nudge_y=0.28,
            show_legend=False,
        )
        + facet_wrap("device")
        + scale_x_log10(labels=count_breaks)
        + scale_y_log10(
            breaks=[0.01, 0.1, 1, 10, 100, 1000], labels=lambda v: [f"{x:g}" for x in v]
        )
        + expand_limits(y=4000, x=1.0e8)
        + scale_color_manual(values=CALL_COLORS)
        + labs(
            x="Markers in the batch",
            y="Elapsed time (ms)",
            title="Time for the chi-squared test of a batch",
            subtitle="Each panel compares a GPU with one core of the CPU in the same computer",
        )
        + look((7.6, 4.4))
    )


def stages_plot(summary: pd.DataFrame, smallest: int = 100_000) -> ggplot:
    """Where the time of a chi-squared GPU call goes, for each marker of the batch."""
    chi_squared = short_devices(
        summary[(summary["kernel"] == "ChiSquared") & (summary["markers"] >= smallest)]
    )
    points = chi_squared.melt(
        id_vars=["device", "markers"],
        value_vars=list(STAGES),
        var_name="stage",
        value_name="seconds",
    )
    points = categories(points, "stage", STAGES)
    points["nanoseconds"] = 1.0e9 * points["seconds"] / points["markers"]
    sizes = sorted(points["markers"].unique())
    points["batch"] = pd.Categorical(
        points["markers"].map(count_label), [count_label(size) for size in sizes]
    )
    return (
        ggplot(points, aes("batch", "nanoseconds", fill="stage"))
        + geom_col(
            position=position_stack(reverse=True), width=0.45, color="white", size=0.6
        )
        + facet_wrap("device")
        + scale_fill_manual(values=STAGE_COLORS)
        + labs(
            x="Markers in the batch",
            y="Time for one marker (ns)",
            title="Where the time of a GPU call goes",
            subtitle="Chi-squared test, median time of each stage",
        )
        + look((7.6, 4.4))
    )


def render_plots(summary: pd.DataFrame, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    plots = {
        "cuda_speedup": speedup_plot(summary),
        "cuda_timing": timing_plot(summary),
        "cuda_stages": stages_plot(summary),
    }
    # Without a date and with fixed ids, the same input gives the same file.
    with mpl.rc_context({"svg.hashsalt": "rsx"}):
        for stem, plot in plots.items():
            plot.save(
                output_dir / f"{stem}.svg", verbose=False, metadata={"Date": None}
            )
            plot.save(
                output_dir / f"{stem}.pdf",
                verbose=False,
                metadata={"CreationDate": None},
            )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        nargs="+",
        default=COVERAGE_FILES,
        help="Raw measurements, by default the two coverage files in benchmarks/results",
    )
    parser.add_argument(
        "--summary", type=Path, help="Optional path for the medians, as CSV"
    )
    parser.add_argument(
        "--normalized",
        type=Path,
        help="Optional path for the parsed per-repetition measurements",
    )
    parser.add_argument("--output", type=Path, default=Path("docs/figures"))
    args = parser.parse_args()

    measurements = pd.concat(
        [load_benchmark(path) for path in args.input], ignore_index=True
    )
    summary = summarize_benchmark(measurements)
    for path, table in [(args.summary, summary), (args.normalized, measurements)]:
        if path is not None:
            path.parent.mkdir(parents=True, exist_ok=True)
            table.to_csv(path, index=False)
    render_plots(summary, args.output)
    print(f"Wrote the CUDA figures under {args.output}")


if __name__ == "__main__":
    main()
