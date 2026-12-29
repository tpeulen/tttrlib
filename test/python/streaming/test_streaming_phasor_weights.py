"""`StreamingPhasor` with weights: g and s are weighted means.

g = sum(w cos(phase)) / sum(w) and s = sum(w sin(phase)) / sum(w). A photon pushed with
the weight 2 counts like the same photon pushed twice.
"""
import numpy as np
import pytest
import tttrlib

FREQUENCY, N, RESOLUTION = 80.0, 256, 12.5e-9 / 256        # MHz, channels, seconds per channel


def reference(microtimes, weights):
    phase = 2.0 * np.pi * FREQUENCY * 1e6 * RESOLUTION * np.asarray(microtimes, dtype=float)
    w = np.asarray(weights, dtype=float)
    return (w * np.cos(phase)).sum() / w.sum(), (w * np.sin(phase)).sum() / w.sum()


def pushed(microtimes, weights):
    phasor = tttrlib.StreamingPhasor(FREQUENCY, N, RESOLUTION)
    for microtime, weight in zip(microtimes, weights):
        phasor.push_photon(int(microtime), float(weight))
    return phasor


def test_g_and_s_are_weighted_means():
    rng = np.random.default_rng(1)
    microtimes = rng.integers(0, N, 500)
    weights = rng.uniform(0.2, 3.0, 500)
    phasor = pushed(microtimes, weights)
    g, s = reference(microtimes, weights)
    assert phasor.g() == pytest.approx(g, rel=1e-12)
    assert phasor.s() == pytest.approx(s, rel=1e-12)
    got = list(phasor.get_phasor())
    assert got[:2] == pytest.approx([g, s], rel=1e-12)
    assert got[2] == 500


def test_a_weight_of_two_counts_like_two_photons():
    microtimes = [10, 40, 90, 200]
    twice = pushed(microtimes + microtimes[:2], [1.0] * 6)
    weighted = pushed(microtimes, [2.0, 2.0, 1.0, 1.0])
    assert weighted.g() == pytest.approx(twice.g(), rel=1e-12)
    assert weighted.s() == pytest.approx(twice.s(), rel=1e-12)
    assert weighted.g() ** 2 + weighted.s() ** 2 <= 1.0


def test_photons_of_weight_one_are_the_plain_mean():
    microtimes = np.random.default_rng(2).integers(0, N, 300)
    phasor = tttrlib.StreamingPhasor(FREQUENCY, N, RESOLUTION)
    for microtime in microtimes:
        phasor.push_photon(int(microtime))
    g, s = reference(microtimes, np.ones(300))
    assert phasor.g() == pytest.approx(g, rel=1e-12)
    assert phasor.s() == pytest.approx(s, rel=1e-12)


def test_weights_that_add_up_to_zero_give_zero():
    phasor = pushed([10, 10], [1.0, -1.0])
    assert phasor.g() == 0.0 and phasor.s() == 0.0
    phasor.clear()
    assert list(phasor.get_phasor()) == [0.0, 0.0, 0.0]
