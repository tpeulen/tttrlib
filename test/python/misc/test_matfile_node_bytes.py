"""`MatFile.set_node_real` and `set_node_imag`: the bytes have to fit the dimensions of the node."""
import numpy as np
import pytest
import tttrlib
import tttrlib.matfile as tm

MAT_DOUBLE, MAT_CHAR, MAT_INT16 = 6, 4, 10
MI_DOUBLE, MI_INT16, MI_UTF8 = 9, 3, 16


def as_bytes(values, kind):
    return np.frombuffer(np.asarray(values, dtype=kind).tobytes(order="F"), dtype=np.uint8)


def test_too_few_and_too_many_bytes_are_refused():
    mf = tttrlib.MatFile()
    node = mf.add_node("a", MAT_DOUBLE, [2, 3], MI_DOUBLE)
    for n in (5, 7):
        with pytest.raises((ValueError, RuntimeError), match="48 bytes are needed"):
            mf.set_node_real(node, as_bytes(np.zeros(n), "f8"))
    mf.set_node_real(node, as_bytes(np.arange(6.0), "f8"))


def test_the_imaginary_part_is_checked_too():
    mf = tttrlib.MatFile()
    node = mf.add_node("z", MAT_INT16, [4, 1], MI_INT16, True, False, MI_INT16)
    mf.set_node_real(node, as_bytes([1, 2, 3, 4], "i2"))
    with pytest.raises((ValueError, RuntimeError), match="8 bytes are needed"):
        mf.set_node_imag(node, as_bytes([1, 2, 3], "i2"))
    mf.set_node_imag(node, as_bytes([5, 6, 7, 8], "i2"))


def test_text_in_utf8_needs_one_byte_per_character_or_more():
    mf = tttrlib.MatFile()
    node = mf.add_node("s", MAT_CHAR, [1, 3], MI_UTF8)
    with pytest.raises((ValueError, RuntimeError), match="at least 3 bytes"):
        mf.set_node_real(node, np.frombuffer(b"ab", dtype=np.uint8))
    mf.set_node_real(node, np.frombuffer("a\u00e4b".encode("utf_8"), dtype=np.uint8))


def test_arrays_written_through_savemat_are_read_back(tmp_path):
    values = {"a": np.arange(6.0).reshape(2, 3), "z": np.array([1 + 2j, 3 - 1j]), "s": "a\u00e4b",
              "b": np.array([True, False, True])}
    path = str(tmp_path / "x.mat")
    tm.savemat(path, values)
    back = tm.loadmat(path)
    np.testing.assert_array_equal(back["a"], values["a"])
    np.testing.assert_array_equal(np.ravel(back["z"]), values["z"])
    assert str(np.ravel(back["s"])[0]) == values["s"]
