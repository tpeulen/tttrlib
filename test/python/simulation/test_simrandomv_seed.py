"""`SimRandomV.seed`: the same seed gives the same numbers, whatever was drawn before.

`draw()` computes two sets of normals and keeps the second for its next call. A new
seed drops a set that is kept.
"""
import numpy as np
import pytest

tttrlib = pytest.importorskip("tttrlib")

if not hasattr(tttrlib, "SimRandomV"):
    pytest.skip("tttrlib built without the SIMD primitive", allow_module_level=True)


def fresh(seed, draws):
    rng = tttrlib.SimRandomV()
    rng.seed(seed)
    return [list(rng.draw()) for _ in range(draws)]


@pytest.mark.parametrize("draws_before", [0, 1, 2, 3, 7])
def test_the_first_draws_after_seed_are_those_of_the_seed(draws_before):
    rng = tttrlib.SimRandomV()
    rng.seed(111)
    for _ in range(draws_before):
        rng.draw()
    rng.seed(4242)
    assert [list(rng.draw()) for _ in range(4)] == fresh(4242, 4)


def test_two_seeds_give_different_numbers():
    assert fresh(1, 2) != fresh(2, 2)
