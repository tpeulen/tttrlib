"""A text column is written and read in bulk: one crossing for its dictionary, one for its codes.

``set_numpy`` of strings made one ``push_string`` call per row (a hash lookup and a SWIG crossing
each) and ``numpy()`` one ``string_at`` per row: ChiSurf's Burst MLE renamed three text columns
of a 22 k-burst table (65 k calls, 1.3 s) and read the burst files' names back (87 k calls,
1.3 s) at every hand-over. Into an empty column the dictionary is now built in first-appearance
order -- the one ``push_string`` builds -- and installed with ``set_dictionary`` and
``set_codes``; ``numpy()`` indexes the dictionary by the codes view. The column must hold exactly
what the per-row calls gave.
"""
import os
import sys
from pathlib import PurePosixPath

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import tttrlib




def _contents(column):
    return list(column.dictionary()), np.asarray(column.get_codes_view()).tolist(), [
        column.string_at(i) for i in range(column.size())]


def test_text_written_in_bulk_is_the_column_push_string_makes():
    rng = np.random.default_rng(0)
    names = np.array([f"/data/m{k}.pto/run ({k % 3})" for k in rng.integers(0, 40, 5000)], dtype=object)
    bulk = tttrlib.DataStore("bulk")
    bulk.add("t", names)
    col = bulk["t"]
    assert col.type() == tttrlib.ColumnType_String
    dictionary, codes, text = _contents(col)
    # first-appearance order, the codes into it: what one push_string per row assigns
    expected = list(dict.fromkeys(names.tolist()))
    assert dictionary == expected
    assert codes == [expected.index(v) for v in names.tolist()]
    assert text == names.tolist()


def test_objects_are_written_as_their_text_and_a_list_works_too():
    s = tttrlib.DataStore("o")
    s.add("p", np.array([PurePosixPath(p) for p in ("/a/b.ptu", "/a/c.ptu", "/a/b.ptu")], dtype=object))
    s.add("l", ["x", "y", "x", "x"][:3])
    assert [s["p"].string_at(i) for i in range(3)] == ["/a/b.ptu", "/a/c.ptu", "/a/b.ptu"]
    assert list(s["l"].dictionary()) == ["x", "y"]


def test_text_read_in_bulk_is_string_at_per_row():
    s = tttrlib.DataStore("r")
    values = np.array(["b", "a", "b", "", "c", "a"], dtype=object)
    s.add("t", values)
    got = s["t"].numpy()
    assert got.dtype == object
    assert got.tolist() == [s["t"].string_at(i) for i in range(len(values))] == values.tolist()
    assert np.asarray(s["t"]).tolist() == values.tolist()
    assert s["t"].labels() == ["b", "a", "", "c"]


def test_an_empty_text_column_reads_empty():
    s = tttrlib.DataStore("e")
    s.add("t", np.array([], dtype=object))
    assert s["t"].numpy().tolist() == []
