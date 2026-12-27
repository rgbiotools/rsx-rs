"""DataFrame adapters for pyrsx high-level API.

Uses narwhals to provide a lightweight, zero-dependency (beyond narwhals)
way to accept and return pandas, polars, pyarrow, and any other
narwhals-compatible DataFrame without forcing a hard dependency on any
particular library.

This is central to the "backend agnostic" design of pyrsx:

- Internal I/O and Rust ↔ Python data exchange prefers pyarrow (efficient
  interchange format, already a dependency for the Arrow paths).
- All DataFrames exposed to users (MarkerTable data, command results, etc.)
  are immediately wrapped via `to_narwhals(...)`.
- The returned narwhals objects are fully backend-agnostic. Concrete
  backends only appear when the user explicitly requests them
  (`.to_pandas()`, `to_dataframe(backend=...)`, etc.) or when using
  `from_dataframe` input.

See also `_read_core_tsv` (for reading rsx core TSV outputs without
any pandas fallback) and the top-level docs in `src/lib.rs`.

This follows modern Python scientific ecosystem best practices for
"write once, run anywhere" DataFrame code.
"""

from __future__ import annotations

import re
from typing import Any, Literal, Protocol, TypeVar

import narwhals as nw

try:
    # narwhals < 2.x
    from narwhals.typing import IntoDataFrame, DataFrame as NWDataFrame  # type: ignore[attr-defined]
except ImportError:
    # narwhals >= 2.x renamed DataFrame -> DataFrameT
    from narwhals.typing import IntoDataFrame, DataFrameT as NWDataFrame  # type: ignore[attr-defined]

DF = TypeVar("DF", bound=IntoDataFrame)


class DataFrameAdapter(Protocol):
    """Protocol for objects that can be converted to/from narwhals DataFrames."""

    def __narwhals_dataframe__(self) -> Any: ...


def _from_native(df: Any, *, pass_through: bool = False) -> Any:
    """Bridge nw.from_native across the narwhals 1.x / 2.x signature change.

    narwhals 1.x: keyword was `strict` (default True; False = pass through).
    narwhals 2.x: keyword is `pass_through` (default False = strict).
    """
    try:
        return nw.from_native(df, pass_through=pass_through)
    except TypeError:
        return nw.from_native(df, strict=not pass_through)  # type: ignore[call-arg]


def to_narwhals(df: IntoDataFrame | NWDataFrame) -> NWDataFrame:
    """Convert any supported DataFrame-like to a narwhals DataFrame."""
    return _from_native(df, pass_through=True)  # type: ignore[return-value]


# Name of a column that pyarrow makes of the row labels of a pandas frame
_ROW_LABELS = re.compile(r"__index_level_\d+__")


def _arrow_index(table: Any) -> tuple[Any, list[str]]:
    """Recover physical and metadata-only pandas index columns in level order."""
    import pyarrow as pa

    named = []
    for level in (table.schema.pandas_metadata or {}).get("index_columns", []):
        if isinstance(level, str):
            if level in table.column_names and not _ROW_LABELS.fullmatch(level):
                named.append(level)
            continue

        # A named RangeIndex can hold the only copy of the marker identifiers.
        if not isinstance(level, dict) or level.get("kind") != "range":
            continue
        name = level.get("name")
        if name is None or name in table.column_names:
            continue
        values = range(level["start"], level["stop"], level["step"])
        if len(values) != table.num_rows:
            raise ValueError(
                f"Arrow index {name!r} has {len(values)} entries for {table.num_rows} rows. "
                "Convert with preserve_index=True before slicing or filtering."
            )
        table = table.add_column(
            len(named), str(name), pa.array(values, type=pa.int64())
        )
        named.append(str(name))
    return table, named


def table_columns(df: Any) -> NWDataFrame:
    """The columns of a table as a narwhals DataFrame, with the index of pandas resolved.

    An index without a name has row labels, such as those left by a filter or a sort, and is
    dropped. An index with a name is data and gives the first columns, one for each named level,
    so that `df.set_index("id")` is the same table as `df`. An index with the name of a column
    repeats that column and is dropped. This also holds for the columns that an index has become
    in a pyarrow table. Other frames do not record which columns were an index, so there only
    the row labels are known, by the name that pyarrow gives them.
    """
    native = nw.to_native(df, pass_through=True)
    named: list[str] = []
    if nw.dependencies.is_pandas_like_dataframe(native):
        names = native.index.names
        labels = [
            level
            for level, name in enumerate(names)
            if name is None or name in native.columns
        ]
        if labels:
            native = native.reset_index(level=labels, drop=True)
        if len(labels) < len(names):
            native = native.reset_index()
    elif nw.dependencies.is_pyarrow_table(native):
        native, named = _arrow_index(native)

    frame = to_narwhals(native)
    columns = named + [
        name
        for name in frame.columns
        if name not in named and not _ROW_LABELS.fullmatch(str(name))
    ]
    return frame if columns == list(frame.columns) else frame.select(columns)


def from_narwhals(
    df: NWDataFrame,
    *,
    backend: Literal["pandas", "polars", "pyarrow", "auto"] = "auto",
) -> Any:
    """
    Convert a narwhals DataFrame back to the desired native backend.

    If backend="auto", try to return the same flavor as the original input
    when possible (best-effort). Falls back to pandas.
    """
    if backend == "auto":
        # Narwhals can sometimes preserve the original implementation
        try:
            return df.to_native()
        except Exception:
            backend = "pandas"

    if backend == "pandas":
        return df.to_pandas()
    if backend == "polars":
        return df.to_polars()
    if backend == "pyarrow":
        return df.to_arrow()

    # Fallback
    return df.to_pandas()


def is_dataframe_like(obj: Any) -> bool:
    """Check whether an object can be treated as a DataFrame by our adapters."""
    try:
        result = _from_native(obj, pass_through=True)
    except Exception:
        return False
    # narwhals 2.x: pass_through=True returns the input unchanged when not
    # recognized; only treat as DataFrame-like if it really wrapped it.
    return result is not obj or hasattr(obj, "__dataframe__")
