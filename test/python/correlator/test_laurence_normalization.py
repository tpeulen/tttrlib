"""Light without correlation gives 1 at every lag, also where the lag bins are wide.

``laurence`` counts the pairs of the lags ``x[k] ... x[k+1] - 1``. Its normalisation took the overlap of
the two streams at ``x[k]``, the shortest of them, so the curve fell below 1 by
``(width - 1) / 2 / (T - x[k])``: 0.4 % at a tenth of the measurement time ``T`` with eight bins per
octave, 5 to 13 % beyond half of it. Short lags were right and must stay as they were.
"""

import numpy as np
import pytest
import tttrlib


def _curve(t1, t2, n_bins, n_casc):
    """Lag edges, normalised curve and pair counts."""
    c = tttrlib.Correlator(n_bins=n_bins, n_casc=n_casc, method="laurence")
    c.set_macrotimes(t1, t2)
    c.set_weights(np.ones(len(t1)), np.ones(len(t2)))
    return np.array(c.x_axis).astype(float), np.array(c.correlation), np.array(c.get_corr())


def _cascades(n, n_bins):
    """Enough of them for the lag axis to pass the end of the data."""
    return int(np.ceil(np.log2(n / n_bins))) + 1


@pytest.mark.parametrize("n", [10_000, 40_000])
@pytest.mark.parametrize("n_bins", [4, 8, 17])
def test_constant_light_is_one_at_every_lag(n, n_bins):
    """One photon in every tick: no noise, every bin is 1 to within the rounding to whole ticks."""
    t = np.arange(n, dtype=np.uint64)
    x, g, _ = _curve(t, t, n_bins, _cascades(n, n_bins))
    assert x[-1] > n  # one bin is cut by the end of the data
    sel = np.flatnonzero((x > 0) & (n - x > 200))
    middle = 0.5 * (x[sel] + np.minimum(x[sel + 1], n))
    np.testing.assert_array_less(np.abs(g[sel] - 1.0), 2.0 / (n - middle))


@pytest.mark.parametrize("n", [1_000_000, 10_000_000])
@pytest.mark.parametrize("n_bins", [4, 9])
def test_uncorrelated_photons_are_one_on_average(n, n_bins):
    """Two independent streams of 10,000 photons, 40 times: 1 within four standard errors."""
    runs = []
    for seed in range(40):
        rng = np.random.default_rng(seed)
        t1, t2 = (np.sort(rng.integers(0, n, 10_000)).astype(np.uint64) for _ in range(2))
        x, g, _ = _curve(t1, t2, n_bins, _cascades(n, n_bins))
        runs.append(g)
    sel = (x > 1e-3 * n) & (x < 0.7 * n)
    mean = np.mean(runs, axis=0)[sel]
    error = np.std(runs, axis=0, ddof=1)[sel] / np.sqrt(len(runs))
    assert np.max(np.abs(mean - 1.0) / error) < 4.0
    assert error[-4:].max() < 2e-3  # the curve was 0.05 to 0.2 low there


def test_short_lags_are_unchanged():
    """In the first cascade a bin is one tick wide: its mean lag is its edge, the old rule was right."""
    rng = np.random.default_rng(3)
    t = np.sort(rng.integers(0, 5_000, 2_000)).astype(np.uint64)
    x, g, pairs = _curve(t, t, 17, 5)
    span = int(t[-1]) - int(t[0])
    for k in range(1, 17):
        assert x[k + 1] - x[k] == 1
        s1 = np.count_nonzero(t <= t[-1] - np.uint64(k))
        s2 = np.count_nonzero(t >= t[0] + np.uint64(k))
        assert g[k] == pytest.approx(pairs[k] * (span - k) / (s1 * s2), rel=1e-12)


def _ring(rng, n, molecules, tau_d, length):
    """Photon times of molecules that diffuse on a ring through a Gaussian focus (radius 1)."""
    steps = rng.standard_normal((n, molecules)) * np.sqrt(0.5 / tau_d)  # 2 D per tick, tau_d = 1 / 4 D
    place = np.cumsum(steps, axis=0) + rng.random(molecules) * length
    place -= length * np.round(place / length)
    light = np.exp(-2.0 * place**2).sum(axis=1)
    return np.repeat(np.arange(n, dtype=np.uint64), rng.poisson(0.2 * light / light.mean()))


def _ring_curve(lag, molecules, tau_d, length):
    """The exact correlation of that light: the Fourier series of the diffusion on the ring."""
    q2 = (2.0 * np.pi * np.arange(1, 60) / length) ** 2
    return 1.0 + 2.0 / molecules * np.exp(-0.25 * q2 * (1.0 + np.asarray(lag)[:, None] / tau_d)).sum(1)


def _diffusion_time(lag, g, molecules, length):
    """Least squares with amplitude and baseline free, as in any FCS fit."""
    best = (np.inf, 0.0)
    for tau_d in np.arange(100.0, 400.0):
        shape = _ring_curve(lag, molecules, tau_d, length) - 1.0
        design = np.column_stack([shape, np.ones(len(lag))])
        rest = g - design @ np.linalg.lstsq(design, g, rcond=None)[0]
        best = min(best, (float(rest @ rest), tau_d))
    return best[1]


def test_the_diffusion_time_of_a_simulation_is_found():
    """Four molecules, diffusion time 200 ticks, 20 runs of 1,000 diffusion times."""
    n, molecules, tau_d, length = 200_000, 4, 200.0, 8.0
    runs = []
    for seed in range(20):
        t = _ring(np.random.default_rng(seed), n, molecules, tau_d, length)
        x, g, _ = _curve(t, t, 8, _cascades(n, 8))
        runs.append(g)
    lag = 0.5 * (x[:-1] + x[1:] - 1.0)  # a value belongs to the mean lag of its bin
    mean = np.mean(runs, axis=0)[:-1]
    sel = (lag > 2) & (lag < 20 * tau_d)
    assert _diffusion_time(lag[sel], mean[sel], molecules, length) == pytest.approx(tau_d, rel=0.08)
    short = (lag > 2) & (lag < 10)
    exact = _ring_curve(lag[short], molecules, tau_d, length)
    assert np.mean(mean[short] / exact) == pytest.approx(1.0, abs=0.03)
