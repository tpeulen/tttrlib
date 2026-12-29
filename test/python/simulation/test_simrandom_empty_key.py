"""`SimRandom.init_by_array` needs at least one number."""
import numpy as np
import pytest
import tttrlib


def test_an_empty_key_is_refused():
    rng = tttrlib.SimRandom(1)
    with pytest.raises((ValueError, RuntimeError), match="at least one number"):
        rng.init_by_array(np.array([], dtype=np.uint32))


def test_a_key_of_one_number_seeds_the_generator():
    a, b = tttrlib.SimRandom(1), tttrlib.SimRandom(2)
    a.init_by_array(np.array([77], dtype=np.uint32))
    b.init_by_array(np.array([77], dtype=np.uint32))
    assert [a.randomUInt() for _ in range(5)] == [b.randomUInt() for _ in range(5)]
