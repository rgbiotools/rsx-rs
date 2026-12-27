"""Arrow may keep a named pandas RangeIndex outside the physical columns."""

import pandas as pd
import pyarrow as pa
import pytest

from pyrsx._adapters import table_columns


@pytest.mark.parametrize("start, step", [(0, 1), (10, 3), (12, -2)])
def test_named_range_matches_explicit_column(start, step):
    frame = pd.DataFrame(
        {"sequence": ["AC", "TG", "GG"], "fish": [0, 2, 4]},
        index=pd.RangeIndex(start, start + 3 * step, step, name="id"),
    )
    table = pa.Table.from_pandas(frame)
    assert "id" not in table.column_names
    expected = pa.Table.from_pandas(frame.reset_index(), preserve_index=False)
    assert table_columns(table).to_native().equals(expected)
    assert table.column_names == ["sequence", "fish"]


def test_range_cannot_replace_a_real_column():
    frame = pd.DataFrame({"id": [9, 7], "sequence": ["AC", "GT"]}).rename_axis("id")
    table = pa.Table.from_pandas(frame)
    assert table_columns(table).to_native().equals(table)


def test_stale_named_range_requires_the_original_row_ids():
    frame = pd.DataFrame({"sequence": ["AG", "AC", "GT"]}).rename_axis("id")
    with pytest.raises(ValueError, match="preserve_index=True"):
        table_columns(pa.Table.from_pandas(frame).slice(1))
    sliced = pa.Table.from_pandas(frame, preserve_index=True).slice(1)
    assert table_columns(sliced).to_native().column("id").to_pylist() == [1, 2]
