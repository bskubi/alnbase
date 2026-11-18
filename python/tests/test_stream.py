"""Cutting a sorted Arrow stream into groups (`stream.groups`).

The cut is found by comparing each row's key with the row before it, a column
at a time, so the cases worth pinning are the ones that comparison could get
wrong: a group crossing a batch boundary, a change at a batch's first row,
nulls in a key, and a key that comes back after its group closed.
"""

from __future__ import annotations

import pyarrow as pa
import pytest

from alnbase_agg.stream import NotGrouped, groups


def cut(a, b, batch_rows):
    table = pa.table({"a": a, "b": b, "v": list(range(len(a)))})
    reader = iter(table.to_batches(max_chunksize=batch_rows))
    return [(key, g.column("v").to_pylist()) for key, g in groups(reader, ["a", "b"])]


@pytest.mark.parametrize("batch_rows", [1, 2, 3, 100])
def test_groups_follow_the_key_across_batches_and_nulls(batch_rows):
    a = ["x", "x", "x", "y", "y", None, None, None]
    b = [1, 1, 2, 2, 2, 1, None, None]
    assert cut(a, b, batch_rows) == [
        (("x", 1), [0, 1]),
        (("x", 2), [2]),
        (("y", 2), [3, 4]),
        ((None, 1), [5]),
        ((None, None), [6, 7]),
    ]


def test_a_key_of_only_nulls_is_one_group():
    assert cut([None, None], [None, None], 1) == [((None, None), [0, 1])]


@pytest.mark.parametrize("batch_rows", [1, 2, 100])
def test_a_key_that_comes_back_is_refused(batch_rows):
    with pytest.raises(NotGrouped):
        cut(["x", "y", "x"], [1, 1, 1], batch_rows)
