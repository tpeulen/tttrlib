"""``write_table`` into a .pto container is saved when it returns.

It returned True and left the container without the object, because the container was never
committed.
"""
import numpy as np
import pytest

import tttrlib


def table(n, first=0.0):
    store = tttrlib.DataStore("t")
    store.add("x", np.arange(n, dtype=float) + first)
    return store


def names(path):
    f = tttrlib.PtoFile()
    assert f.open(path), f.error()
    found = sorted(o.name for o in f.objects())
    f.close()
    return found


def test_a_table_is_there_after_writing_it(tmp_path):
    path = str(tmp_path / "run.pto")
    assert tttrlib.write_table(path + "/bursts", table(3))
    assert names(path) == ["bursts"]
    np.testing.assert_array_equal(tttrlib.read_table(path + "/bursts")["x"].numpy(), [0.0, 1.0, 2.0])


def test_a_second_table_leaves_the_first_and_the_same_name_replaces(tmp_path):
    path = str(tmp_path / "run.pto")
    assert tttrlib.write_table(path + "/bursts", table(3))
    assert tttrlib.write_table(path + "/fits", table(5, 10.0))
    assert tttrlib.write_table(path + "/bursts", table(2, 7.0))
    assert names(path) == ["bursts", "fits"]
    np.testing.assert_array_equal(tttrlib.read_table(path + "/bursts")["x"].numpy(), [7.0, 8.0])
    assert tttrlib.read_table(path + "/fits").n_rows() == 5


def test_a_container_that_cannot_be_written_raises(tmp_path):
    with pytest.raises(Exception):
        tttrlib.write_table(str(tmp_path / "no" / "such" / "folder.pto") + "/bursts", table(1))
