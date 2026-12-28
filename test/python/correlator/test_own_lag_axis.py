"""A lag axis of the user's own (``Correlator.set_x_axis``).

The lags could be set on the curve only, and nothing was computed for them: the new lags stood beside the
values of the standard axis, and the part of the output behind the last of them was read from memory that
no longer belonged to the axis.
"""

import numpy as np
import pytest
import tttrlib

LAGS = [1, 3, 4, 10, 11, 40, 200, 1000]


def _photons(n=3000, span=20_000, seeds=(1, 2)):
    return [np.sort(np.random.default_rng(s).integers(0, span, n)).astype(np.uint64) for s in seeds]


def _correlator(t1, t2, method="laurence", w1=None, w2=None):
    c = tttrlib.Correlator(n_bins=4, n_casc=6, method=method)
    c.set_macrotimes(t1, t2)
    c.set_weights(np.ones(len(t1)) if w1 is None else w1, np.ones(len(t2)) if w2 is None else w2)
    return c


def _pairs(t1, t2, lags, w1, w2):
    """Weights of all pairs with a lag in each bin, counted one by one."""
    lag = t2.astype(np.int64)[None, :] - t1.astype(np.int64)[:, None]
    weight = w1[:, None] * w2[None, :]
    return np.array([weight[(lag >= a) & (lag < b)].sum() for a, b in zip(lags[:-1], lags[1:])])


def test_every_bin_holds_the_pairs_of_its_lags():
    t1, t2 = _photons()
    w1, w2 = (np.random.default_rng(s).random(len(t1)) for s in (3, 4))
    c = _correlator(t1, t2, w1=w1, w2=w2)
    c.set_x_axis(LAGS)
    np.testing.assert_array_equal(c.x_axis, LAGS)
    np.testing.assert_allclose(c.get_corr()[:-1], _pairs(t1, t2, LAGS, w1, w2), rtol=1e-12)
    assert len(c.correlation) == len(c.get_corr()) == len(LAGS)
    assert c.correlation[-1] == 0  # the last lag only closes the last bin


def test_the_same_lags_give_the_same_curve():
    """The standard axis, given by hand, changes no value."""
    c = _correlator(*_photons())
    x, g = np.array(c.x_axis), np.array(c.correlation)
    c.set_x_axis([int(v) for v in x])
    np.testing.assert_array_equal(c.x_axis, x)
    np.testing.assert_array_equal(c.correlation, g)


def test_a_computed_curve_is_computed_again():
    t1, t2 = _photons()
    c = _correlator(t1, t2)
    c.run()
    for lags in (LAGS, [5, 50, 500], list(range(1, 200))):  # shorter and longer than the standard axis
        c.set_x_axis(lags)
        ones = np.ones(len(t1))
        np.testing.assert_allclose(c.get_corr()[:-1], _pairs(t1, t2, lags, ones, ones))
        assert len(c.x_axis) == len(c.correlation) == len(lags)


def test_light_without_correlation_gives_one():
    t = np.arange(50_000, dtype=np.uint64)
    c = _correlator(t, t)
    c.set_x_axis([1, 7, 100, 3000, 20_000, 45_000])
    np.testing.assert_allclose(c.correlation[:-1], 1.0, atol=1e-3)


def test_new_bins_bring_back_the_standard_axis():
    c = _correlator(*_photons())
    x, g = np.array(c.x_axis), np.array(c.correlation)
    c.set_x_axis(LAGS)
    c.n_bins = 4
    np.testing.assert_array_equal(c.x_axis, x)
    np.testing.assert_array_equal(c.correlation, g)


@pytest.mark.parametrize("method", ["wahl", "felekyan"])
def test_a_method_with_its_own_axis_says_so(method):
    c = _correlator(*_photons(), method=method)
    x, g = np.array(c.x_axis), np.array(c.correlation)
    with pytest.raises((ValueError, RuntimeError), match="own lag axis.*laurence"):
        c.set_x_axis(LAGS)
    np.testing.assert_array_equal(c.x_axis, x)
    np.testing.assert_array_equal(c.correlation, g)


@pytest.mark.parametrize("lags", [[], [5], [1, 4, 4, 8], [8, 4, 2, 1]])
def test_lags_that_make_no_bins_are_refused(lags):
    c = _correlator(*_photons())
    with pytest.raises((ValueError, RuntimeError), match="lag"):
        c.set_x_axis(lags)
