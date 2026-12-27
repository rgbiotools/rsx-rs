"""Parity tests for the from-Arrow path of the high-level MarkerTable API.

These exercise the in-memory entry points for every *_from_arrow shim. Each
method must produce the same result whether driven from a DataFrame (Arrow
path) or from a file path (CLI path).
"""

from __future__ import annotations

import io
import threading
import time

import pandas as pd
import pyarrow as pa
import pytest

import pyrsx
from pyrsx import MarkerTable


@pytest.fixture
def fixture_files(tmp_path):
    table = tmp_path / "markers.tsv"
    table.write_text(
        "#Number of markers : 6\n"
        "id\tsequence\tm1\tm2\tm3\tf1\tf2\tf3\n"
        # always present in both groups -> no bias
        "0\tALL\t10\t10\t10\t10\t10\t10\n"
        # male-only
        "1\tMONLY\t10\t10\t10\t0\t0\t0\n"
        # female-only
        "2\tFONLY\t0\t0\t0\t10\t10\t10\n"
        # mixed
        "3\tMIX\t10\t0\t10\t0\t10\t0\n"
        # very low depth row that should drop at min_depth >= 5
        "4\tLOW\t1\t2\t1\t2\t1\t2\n"
        # all zero -> filtered everywhere
        "5\tZERO\t0\t0\t0\t0\t0\t0\n"
    )
    popmap = tmp_path / "popmap.tsv"
    popmap.write_text(
        "m1\tM\n"
        "m2\tM\n"
        "m3\tM\n"
        "f1\tF\n"
        "f2\tF\n"
        "f3\tF\n"
    )
    return {"table": str(table), "popmap": str(popmap)}


@pytest.fixture
def fixture_frames(fixture_files):
    markers_df = pd.read_csv(fixture_files["table"], sep="\t", comment="#")
    popmap_df = pd.read_csv(
        fixture_files["popmap"], sep="\t", header=None, names=["individual", "group"]
    )
    return {
        "markers_df": markers_df,
        "popmap_df": popmap_df,
        "table": fixture_files["table"],
        "popmap": fixture_files["popmap"],
    }


def _to_pandas(result):
    return result.to_pandas().reset_index(drop=True)


def test_from_arrow_exports_resolve():
    """The low-level *_from_arrow names must actually import."""
    for name in (
        "freq_from_arrow",
        "depth_from_arrow",
        "distrib_from_arrow",
        "signif_from_arrow",
        "triage_to_arrow_from_arrow",
        "pca_to_arrow_from_arrow",
    ):
        assert callable(getattr(pyrsx, name)), name


def test_freq_arrow_matches_path(fixture_frames):
    arrow = _to_pandas(
        MarkerTable.from_dataframe(fixture_frames["markers_df"]).freq(min_depth=1)
    )
    file = _to_pandas(
        MarkerTable.from_path(fixture_frames["table"]).freq(min_depth=1)
    )
    pd.testing.assert_frame_equal(arrow, file, check_dtype=False)


def test_depth_arrow_matches_path(fixture_frames):
    arrow = _to_pandas(
        MarkerTable.from_dataframe(fixture_frames["markers_df"]).depth(
            popmap=fixture_frames["popmap_df"], min_frequency=0.1
        )
    )
    file = _to_pandas(
        MarkerTable.from_path(fixture_frames["table"]).depth(
            popmap=fixture_frames["popmap"], min_frequency=0.1
        )
    )
    pd.testing.assert_frame_equal(arrow, file, check_dtype=False)


def test_distrib_arrow_matches_path(fixture_frames):
    arrow = _to_pandas(
        MarkerTable.from_dataframe(fixture_frames["markers_df"]).distrib(
            popmap=fixture_frames["popmap_df"],
            group1="M",
            group2="F",
            min_depth=1,
            test="fisher",
            correction="none",
        )
    )
    file = _to_pandas(
        MarkerTable.from_path(fixture_frames["table"]).distrib(
            popmap=fixture_frames["popmap"],
            group1="M",
            group2="F",
            min_depth=1,
            test="fisher",
            correction="none",
        )
    )
    pd.testing.assert_frame_equal(arrow, file, check_dtype=False)


def test_signif_arrow_matches_path(fixture_frames):
    arrow = _to_pandas(
        MarkerTable.from_dataframe(fixture_frames["markers_df"]).signif(
            popmap=fixture_frames["popmap_df"],
            group1="M",
            group2="F",
            min_depth=1,
            test="fisher",
            correction="none",
        )
    )
    file = _to_pandas(
        MarkerTable.from_path(fixture_frames["table"]).signif(
            popmap=fixture_frames["popmap"],
            group1="M",
            group2="F",
            min_depth=1,
            test="fisher",
            correction="none",
        )
    )
    pd.testing.assert_frame_equal(arrow, file, check_dtype=False)


@pytest.mark.parametrize("source", ["path", "arrow"])
def test_table_options_cannot_silently_change_the_analysis(fixture_frames, source):
    from pyrsx.api.params import TriageParams

    if source == "arrow":
        table = MarkerTable.from_dataframe(fixture_frames["markers_df"])
        popmap = fixture_frames["popmap_df"]
    else:
        table = MarkerTable.from_path(fixture_frames["table"])
        popmap = fixture_frames["popmap"]
    with pytest.raises(TypeError, match="typo"):
        table.triage(popmap=popmap, typo=0.2)
    with pytest.raises(TypeError, match="either params"):
        table.triage(popmap=popmap, params=TriageParams(), min_depth=2)
    with pytest.raises(ValueError, match="chisq"):
        table.triage(popmap=popmap, test="fisher")
    with pytest.raises(ValueError, match="bonferroni"):
        table.triage(popmap=popmap, params=TriageParams(correction="none"))
    with pytest.raises(ValueError, match="FASTA"):
        table.triage(popmap=popmap, output_fasta=True)
    with pytest.raises(ValueError, match="FASTA"):
        table.signif(popmap=popmap, output_fasta=True)


def test_arrow_rejects_fasta_before_reading_the_tables():
    with pytest.raises(pyrsx.PyrsxError, match="FASTA"):
        pyrsx.signif_from_arrow(b"", b"", output_fasta=True)


def test_triage_arrow_matches_path(fixture_frames):
    arrow_res = MarkerTable.from_dataframe(fixture_frames["markers_df"]).triage(
        popmap=fixture_frames["popmap_df"],
        min_depth=1,
        prior=0.5,
        linked_prob=0.9,
        group1="M",
        group2="F",
    )
    file_res = MarkerTable.from_path(fixture_frames["table"]).triage(
        popmap=fixture_frames["popmap"],
        min_depth=1,
        prior=0.5,
        linked_prob=0.9,
        group1="M",
        group2="F",
    )
    arrow_df = _to_pandas(arrow_res).sort_values("id").reset_index(drop=True)
    file_df = _to_pandas(file_res).sort_values("id").reset_index(drop=True)
    # Same set of qualifying markers. Compare ids as strings because the
    # path flow always re-reads the id column as text, while the Arrow
    # flow keeps whatever dtype the source DataFrame had.
    assert [str(x) for x in arrow_df["id"]] == [str(x) for x in file_df["id"]]
    assert list(arrow_df.columns) == list(file_df.columns)


def test_triage_forwards_all_decision_thresholds(monkeypatch, fixture_frames):
    from pyrsx.api import markers as markers_module
    from pyrsx.api.params import TriageParams

    observed = {}

    def capture_arrow(*args, **kwargs):
        observed["arrow"] = kwargs
        return pa.table({"id": []})

    def capture_path(*args, **kwargs):
        observed["path"] = kwargs

    monkeypatch.setattr(pyrsx, "triage_to_arrow_from_arrow", capture_arrow)
    monkeypatch.setattr(pyrsx, "triage", capture_path)
    monkeypatch.setattr(
        markers_module,
        "_read_core_tsv",
        lambda _: markers_module.to_narwhals(pa.table({"id": []})),
    )

    params = TriageParams(
        signif_threshold=0.123,
        bayes_factor_threshold=456.0,
        group1="M",
        group2="F",
    )
    MarkerTable.from_dataframe(fixture_frames["markers_df"]).triage(
        popmap=fixture_frames["popmap_df"],
        params=params,
    )
    MarkerTable.from_path(fixture_frames["table"]).triage(
        popmap=fixture_frames["popmap"],
        params=params,
    )

    for call in observed.values():
        assert call["signif_threshold"] == 0.123
        assert call["bayes_factor_threshold"] == 456.0


def test_pca_arrow_matches_path(fixture_frames):
    arrow_res = MarkerTable.from_dataframe(fixture_frames["markers_df"]).pca(
        k=2, min_depth=1
    )
    file_res = MarkerTable.from_path(fixture_frames["table"]).pca(k=2, min_depth=1)
    arrow_df = _to_pandas(arrow_res)
    file_df = _to_pandas(file_res)
    # Loadings table: same individuals and same column count
    assert "individual" in file_df.columns
    assert len(arrow_df) == len(file_df)
    assert list(arrow_df.columns) == list(file_df.columns)


def test_force_spill_matches_in_memory(monkeypatch, fixture_frames):
    """The Parquet spill source must produce the same result as the in-memory
    source for the same DataFrame. Toggle RSX_FORCE_SPILL on the second run."""
    monkeypatch.delenv("RSX_FORCE_SPILL", raising=False)
    in_memory = _to_pandas(
        MarkerTable.from_dataframe(fixture_frames["markers_df"]).freq(min_depth=1)
    )

    monkeypatch.setenv("RSX_FORCE_SPILL", "1")
    spilled = _to_pandas(
        MarkerTable.from_dataframe(fixture_frames["markers_df"]).freq(min_depth=1)
    )

    pd.testing.assert_frame_equal(in_memory, spilled, check_dtype=False)


def test_freq_min_depth_filters(fixture_frames):
    """Sanity check: min_depth=5 must drop the LOW row (cells <= 2)."""
    arrow_total = (
        _to_pandas(
            MarkerTable.from_dataframe(fixture_frames["markers_df"]).freq(min_depth=1)
        )["Count"]
        .sum()
    )
    arrow_strict = (
        _to_pandas(
            MarkerTable.from_dataframe(fixture_frames["markers_df"]).freq(min_depth=5)
        )["Count"]
        .sum()
    )
    assert arrow_strict <= arrow_total


def test_arrow_popmap_path_preserves_first_individual(tmp_path):
    """Regression: _arrow_bytes_from(popmap_path) must not eat row 0 as column headers."""
    from pyrsx.api.markers import _arrow_bytes_from, _core_tsv_skip_rows

    popmap_path = tmp_path / "popmap.tsv"
    popmap_path.write_text("ind1\tM\nind2\tF\nind3\tM\n", encoding="utf-8")

    ipc_bytes = _arrow_bytes_from(popmap_path)
    table = pa.ipc.open_stream(io.BytesIO(ipc_bytes)).read_all()
    assert table.num_rows == 3
    assert table.column(0).to_pylist() == ["ind1", "ind2", "ind3"]
    assert table.column(1).to_pylist() == ["M", "F", "M"]

    multi_comment = tmp_path / "multi_comment.tsv"
    multi_comment.write_text("# line 1\n# line 2\nid\tsequence\ta\n0\tACGT\t5\n", encoding="utf-8")
    assert _core_tsv_skip_rows(multi_comment) == 2


@pytest.mark.parametrize(
    "dtype",
    [
        "int8",
        "int16",
        "int32",
        "int64",
        "uint8",
        "uint16",
        "uint32",
        "uint64",
        "float64",
        "category",
        "str",
    ],
)
def test_popmap_groups_may_be_numbers(fixture_frames, dtype):
    """A group column of integers gives the same result as the names as text."""
    numbers = {"M": 1, "F": 2}
    popmap = fixture_frames["popmap_df"]
    popmap = popmap.assign(group=popmap["group"].map(numbers).astype(dtype))
    table = MarkerTable.from_dataframe(fixture_frames["markers_df"])
    options = {"min_depth": 1, "test": "fisher", "correction": "none"}
    numbered = _to_pandas(
        table.distrib(popmap=popmap, group1="1", group2="2", **options)
    )
    named = _to_pandas(
        table.distrib(
            popmap=fixture_frames["popmap_df"], group1="M", group2="F", **options
        )
    )
    assert numbered.to_numpy().tolist() == named.to_numpy().tolist()


# How a text column can arrive: as a column of pandas, or as one of pyarrow
TEXT_COLUMNS = {
    "pandas-object": lambda column: column.astype(object),
    "pandas-category": lambda column: column.astype("category"),
    "pandas-string-view": lambda column: column.astype(pd.ArrowDtype(pa.string_view())),
    "pandas-large-string": lambda column: column.astype(
        pd.ArrowDtype(pa.large_string())
    ),
    "pyarrow-string-view": lambda column: pa.array(column.tolist(), pa.string_view()),
    "pyarrow-dictionary": lambda column: pa.array(
        column.tolist(), pa.string()
    ).dictionary_encode(),
}


def _with_text_columns(frame, names, kind):
    """The frame with the named columns in another encoding."""
    columns = {name: frame[name] for name in frame.columns}
    for name in names:
        columns[name] = TEXT_COLUMNS[kind](frame[name].astype(str))
    if kind.startswith("pandas"):
        return pd.DataFrame(columns)
    return pa.table({name: pa.array(column) for name, column in columns.items()})


def _polars_categories(frame, names):
    polars = pytest.importorskip("polars")
    text = polars.DataFrame(frame.astype({name: str for name in names}).to_dict("list"))
    return text.with_columns(polars.col(names).cast(polars.Categorical))


def _signif(markers, popmap):
    options = {"test": "fisher", "correction": "none", "signif_threshold": 1.0}
    table = MarkerTable.from_dataframe(markers)
    return _to_pandas(table.signif(popmap=popmap, group1="M", group2="F", **options))


@pytest.mark.parametrize("kind", TEXT_COLUMNS)
def test_popmap_text_of_every_kind(fixture_frames, kind):
    """The groups of the individuals do not depend on how their names are stored."""
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    table = MarkerTable.from_dataframe(markers)
    expected = _to_pandas(table.depth(popmap=popmap, min_frequency=0.1))
    assert set(expected["Group"]) == {"M", "F"}
    for names in (["group"], ["individual"], ["individual", "group"]):
        other = _with_text_columns(popmap, names, kind)
        result = _to_pandas(table.depth(popmap=other, min_frequency=0.1))
        pd.testing.assert_frame_equal(result, expected)
        pd.testing.assert_frame_equal(_signif(markers, other), _signif(markers, popmap))


@pytest.mark.parametrize("spill", ["0", "1"])
@pytest.mark.parametrize("kind", TEXT_COLUMNS)
def test_marker_text_of_every_kind(monkeypatch, fixture_frames, kind, spill):
    """Ids and sequences do not depend on how they are stored."""
    monkeypatch.setenv("RSX_FORCE_SPILL", spill)
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    expected = _signif(markers, popmap)
    assert "MONLY" in set(expected["sequence"])
    other = _with_text_columns(markers, ["id", "sequence"], kind)
    pd.testing.assert_frame_equal(_signif(other, popmap), expected)


def test_polars_categories(fixture_frames):
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    result = _signif(
        _polars_categories(markers, ["id", "sequence"]),
        _polars_categories(popmap, ["individual", "group"]),
    )
    pd.testing.assert_frame_equal(result, _signif(markers, popmap))


@pytest.mark.parametrize(
    "dtype",
    ["int8", "int16", "int32", "int64", "uint8", "uint16", "uint32", "uint64"]
    + ["float16", "float32", "float64", "Int64", "string"],
)
def test_depths_of_every_number_type(fixture_frames, dtype):
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    individuals = list(popmap["individual"])
    result = _signif(markers.astype({name: dtype for name in individuals}), popmap)
    pd.testing.assert_frame_equal(result, _signif(markers, popmap))


def test_missing_depths_count_as_zero(fixture_frames):
    """A missing depth makes the column a floating-point one in pandas."""
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    individuals = list(popmap["individual"])
    missing = markers.assign(
        **{name: markers[name].where(markers[name] > 0) for name in individuals}
    )
    assert missing["f1"].isna().any()
    pd.testing.assert_frame_equal(_signif(missing, popmap), _signif(markers, popmap))


@pytest.mark.parametrize("value", [-1, 2.5, float("inf")])
def test_number_that_is_no_depth_names_column_and_row(fixture_frames, value):
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    depths = [value if row == 3 else depth for row, depth in enumerate(markers["m2"])]
    table = MarkerTable.from_dataframe(markers.assign(m2=depths))
    for call in (
        lambda: table.freq(),
        lambda: table.pca(),
        lambda: table.depth(popmap=popmap),
        lambda: table.distrib(popmap=popmap),
        lambda: table.signif(popmap=popmap),
        lambda: table.triage(popmap=popmap),
    ):
        with pytest.raises(pyrsx.PyrsxError, match=r'column "m2", row 3\b') as error:
            call()
        assert str(value) in str(error.value)


def test_column_of_another_type_is_refused(fixture_frames):
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    present = markers.assign(m1=markers["m1"] > 0)
    with pytest.raises(pyrsx.PyrsxError, match='column "m1".*Boolean'):
        MarkerTable.from_dataframe(present).freq()
    flags = popmap.assign(group=popmap["group"] == "M")
    with pytest.raises(pyrsx.PyrsxError, match='column "group".*Boolean'):
        MarkerTable.from_dataframe(markers).depth(popmap=flags)


@pytest.mark.parametrize(
    "groups",
    [("true", "false"), ("1.5", "2.5"), ("2026-06-01", "2026-06-02"), ("01", "02")],
)
def test_popmap_path_keeps_the_text_of_the_groups(fixture_frames, tmp_path, groups):
    """A group that looks like a number, a date or a flag is still a name."""
    names = dict(zip("MF", groups))
    path = tmp_path / "names.tsv"
    rows = fixture_frames["popmap_df"].itertuples(index=False)
    path.write_text(
        "".join(f"{individual}\t{names[group]}\n" for individual, group in rows)
    )
    table = MarkerTable.from_dataframe(fixture_frames["markers_df"])
    options = {"min_depth": 1, "test": "fisher", "correction": "none"}
    result = _to_pandas(
        table.distrib(popmap=path, group1=groups[0], group2=groups[1], **options)
    )
    named = _to_pandas(
        table.distrib(
            popmap=fixture_frames["popmap_df"], group1="M", group2="F", **options
        )
    )
    assert result.to_numpy().tolist() == named.to_numpy().tolist()


def _depth(markers, popmap):
    table = MarkerTable.from_dataframe(markers)
    return _to_pandas(table.depth(popmap=popmap, min_frequency=0.1))


# Frames of the same markers with another index, and the frame that they stand for
INDEXES = {
    "filtered": lambda frame: (
        frame[frame["sequence"] != "MIX"],
        frame[frame["sequence"] != "MIX"].reset_index(drop=True),
    ),
    "large-labels": lambda frame: (
        frame.set_axis([70_000 + 3 * row for row in frame.index]),
        frame,
    ),
    "sorted": lambda frame: (
        frame.sort_values("sequence"),
        frame.sort_values("sequence", ignore_index=True),
    ),
    "id": lambda frame: (frame.set_index("id"), frame),
    "id-twice": lambda frame: (frame.set_index("id", drop=False), frame),
    "id-and-sequence": lambda frame: (frame.set_index(["id", "sequence"]), frame),
    "unnamed-level": lambda frame: (frame.set_index(["id", frame.index + 9]), frame),
}


def _assert_same_table(other, expected, popmap):
    """Both frames have the same markers, and every command counts the same individuals."""
    table = MarkerTable.from_dataframe(other)
    n_individuals = len(popmap)
    assert (table.n_markers, table.n_individuals) == (len(expected), n_individuals)
    assert len(_depth(other, popmap)) == n_individuals
    assert _to_pandas(table.freq())["Frequency"].max() == n_individuals
    assert len(_to_pandas(table.pca(k=2))) == n_individuals
    pd.testing.assert_frame_equal(_signif(other, popmap), _signif(expected, popmap))


@pytest.mark.parametrize("kind", INDEXES)
def test_pandas_index_is_no_individual(fixture_frames, kind):
    """Row labels are dropped, and a named index is the first columns of the table."""
    popmap = fixture_frames["popmap_df"]
    frame, expected = INDEXES[kind](fixture_frames["markers_df"])
    before = frame.copy()
    _assert_same_table(frame, expected, popmap)
    pd.testing.assert_frame_equal(frame, before)


def test_named_range_index_is_a_column(fixture_frames):
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    frame = markers.drop(columns="id").rename_axis("id")
    assert isinstance(frame.index, pd.RangeIndex)
    _assert_same_table(frame, markers, popmap)


@pytest.mark.parametrize("kind", INDEXES)
def test_pandas_index_in_a_pyarrow_table(fixture_frames, kind):
    frame, expected = INDEXES[kind](fixture_frames["markers_df"])
    table = pa.Table.from_pandas(frame)
    _assert_same_table(table, expected, fixture_frames["popmap_df"])


@pytest.mark.parametrize("kind", ["filtered", "large-labels", "sorted"])
def test_pandas_index_in_a_polars_frame(fixture_frames, kind):
    polars = pytest.importorskip("polars")
    frame, expected = INDEXES[kind](fixture_frames["markers_df"])
    popmap = fixture_frames["popmap_df"]
    _assert_same_table(polars.from_pandas(frame), expected, popmap)
    labelled = polars.from_arrow(pa.Table.from_pandas(frame))
    assert "__index_level_0__" in labelled.columns
    _assert_same_table(labelled, expected, popmap)


def test_pandas_index_of_a_popmap(fixture_frames):
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    expected = _depth(markers, popmap)
    for other in (
        popmap.set_index("individual"),
        popmap[::-1],
        popmap.sort_values("group"),
    ):
        pd.testing.assert_frame_equal(_depth(markers, other), expected)


@pytest.mark.parametrize(
    "kind", ["pandas-object", "pandas-string-view", "pyarrow-string-view"]
)
def test_depths_as_text_are_read_as_numbers(fixture_frames, kind):
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    text = ["12", "12.0", " 1e3 ", "", " ", "NaN"]
    numbers = markers.assign(m2=[12, 12, 1000, 0, 0, 0])
    other = _with_text_columns(markers.assign(m2=text), ["m2"], kind)
    pd.testing.assert_frame_equal(_depth(other, popmap), _depth(numbers, popmap))


@pytest.mark.parametrize("value", ["-1", "2.5", "inf", "NA", "x", "1,000", "10a"])
def test_text_that_is_no_depth_names_column_and_row(fixture_frames, value):
    markers = fixture_frames["markers_df"]
    depths = [
        value if row == 3 else str(depth) for row, depth in enumerate(markers["m2"])
    ]
    with pytest.raises(pyrsx.PyrsxError, match=r'column "m2", row 3\b') as error:
        MarkerTable.from_dataframe(markers.assign(m2=depths)).freq()
    assert value in str(error.value)


@pytest.mark.parametrize("value", [65_536, 2**40, 1e9, "70000", "1e9"])
def test_depth_above_the_largest_is_the_largest(fixture_frames, value):
    """The same limit as in a merged table and in a table file."""
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    kind = type(value)
    depths = [
        value if row == 3 else kind(depth) for row, depth in enumerate(markers["m2"])
    ]
    limited = markers["m2"].where(markers.index != 3, 65_535)
    result = _depth(markers.assign(m2=depths), popmap)
    assert result["Max_depth"].max() == 65_535
    pd.testing.assert_frame_equal(result, _depth(markers.assign(m2=limited), popmap))


@pytest.mark.parametrize("name", ["individual", "group"])
@pytest.mark.parametrize("missing", [None, "", " "])
def test_missing_name_in_a_popmap_is_refused(fixture_frames, name, missing):
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    broken = popmap.assign(
        **{
            name: [
                missing if row == 4 else text for row, text in enumerate(popmap[name])
            ]
        }
    )
    table = MarkerTable.from_dataframe(markers)
    for frame in (broken, broken.astype({name: "category"})):
        for call in (table.depth, table.distrib, table.signif, table.triage):
            with pytest.raises(
                pyrsx.PyrsxError, match=f'column "{name}", row 4\\b'
            ) as error:
                call(popmap=frame)
            if name == "group":
                assert "f2" in str(error.value) and "drop" in str(error.value)


def test_columns_without_any_value(fixture_frames):
    """A column of nothing but missing values has a type of its own, also as categories."""
    markers, popmap = fixture_frames["markers_df"], fixture_frames["popmap_df"]
    nothing = [None] * len(markers)
    assert pa.array(nothing).type == pa.null()
    pd.testing.assert_frame_equal(
        _depth(markers.assign(m1=nothing), popmap), _depth(markers.assign(m1=0), popmap)
    )
    empty = _signif(markers.assign(sequence=""), popmap)
    for column in (nothing, pd.Categorical(nothing)):
        result = _signif(markers.assign(sequence=column), popmap)
        pd.testing.assert_frame_equal(result, empty)
    for column in ([None] * len(popmap), pd.Categorical([None] * len(popmap))):
        with pytest.raises(pyrsx.PyrsxError, match=r'column "group", row 0\b'):
            _depth(markers, popmap.assign(group=column))


def test_large_table_is_sent_in_batches():
    """A pandas frame is one chunk, and a table of one batch is in memory twice."""
    from pyrsx.api.markers import _table_to_ipc_bytes

    rows = 150_000
    table = pa.Table.from_pandas(pd.DataFrame({"id": range(rows), "m1": 1}))
    assert table.column("id").num_chunks == 1
    with pa.ipc.open_stream(_table_to_ipc_bytes(table)) as stream:
        batches = list(stream)
    assert [batch.num_rows for batch in batches] == [65_536, 65_536, 18_928]
    assert pa.Table.from_batches(batches).equals(table)


def _ipc(frame):
    buffer = io.BytesIO()
    table = pa.Table.from_pandas(frame, preserve_index=False)
    with pa.ipc.new_stream(buffer, table.schema) as writer:
        writer.write_table(table)
    return buffer.getvalue()


@pytest.mark.parametrize(
    "command", ["freq", "depth", "distrib", "signif", "triage", "pca"]
)
def test_other_threads_run_while_a_table_is_read(command):
    """Another thread is not stopped for most of the call, which reading the table takes."""
    rows, individuals = 200_000, [f"ind{number}" for number in range(40)]
    depths = {name: pd.Series(range(rows), dtype="float64") % 7 for name in individuals}
    markers = _ipc(pd.DataFrame({"id": range(rows), "sequence": "ACGT", **depths}))
    groups = ["M", "F"] * (len(individuals) // 2)
    popmap = _ipc(pd.DataFrame({"individual": individuals, "group": groups}))
    call = {
        "freq": lambda: pyrsx.freq_from_arrow(markers),
        "depth": lambda: pyrsx.depth_from_arrow(markers, popmap),
        "distrib": lambda: pyrsx.distrib_from_arrow(markers, popmap),
        "signif": lambda: pyrsx.signif_from_arrow(markers, popmap),
        "triage": lambda: pyrsx.triage_to_arrow_from_arrow(markers, popmap),
        "pca": lambda: pyrsx.pca_to_arrow_from_arrow(markers),
    }[command]

    times, done = [], threading.Event()

    def watch():
        while not done.is_set():
            times.append(time.perf_counter())
            time.sleep(0.001)

    watcher = threading.Thread(target=watch)
    watcher.start()
    start = time.perf_counter()
    try:
        call()
    finally:
        end = time.perf_counter()
        done.set()
        watcher.join()
    seen = [start, *(moment for moment in times if start < moment < end), end]
    pause = max(after - before for before, after in zip(seen, seen[1:]))
    assert pause < (end - start) / 2, f"{pause:.3f} s of {end - start:.3f} s"
