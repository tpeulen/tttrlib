"""Tail background is conditional on the fitted bins, as is fluorescence."""
import numpy as np
import pytest
import tttrlib


def test_tail_fit_uses_background_in_selected_window():
    n, start, dt, tau = 400, 200, .04, 2.5
    i = np.arange(n)
    data = np.zeros(n)
    data[start:] = 10000 * np.exp(-(i[start:] - start) * dt / tau) + 120
    background = np.ones(n)
    options = tttrlib.DecayFitNExpOptions()
    options.dt = dt
    options.period = n * dt
    options.tail_start = start
    options.include_model = True
    out = tttrlib.DecayFitNExp.fit(data.tolist(), np.zeros(n).tolist(), background.tolist(),
                                  [2.0], [1.0], [0], options)
    model = np.asarray(out.model)
    assert out.lifetimes[0] == pytest.approx(tau, rel=.015)
    np.testing.assert_allclose(model[start:], data[start:], rtol=.02, atol=1)
    assert model[:start].sum() == 0
    assert model.sum() == pytest.approx(data.sum(), rel=1e-6)


def test_polarized_model_totals_ignore_photons_before_tail():
    n, start, dt = 100, 40, .05
    tail = np.exp(-np.arange(n - start) * dt / 2.)
    vv = np.r_[np.full(start, 10000.), 400 * tail]
    vh = np.r_[np.full(start, 200.), 200 * tail]
    options = tttrlib.DecayFitNExpOptions()
    options.dt, options.period, options.tail_start, options.include_model = dt, n * dt, start, True
    out = tttrlib.DecayFitNExp.fit(np.r_[vv, vh].tolist(), np.zeros(n).tolist(), [],
                                  [2.0], [1.0], [1], options)
    model = np.asarray(out.model)
    assert model[:n].sum() == pytest.approx(vv[start:].sum(), rel=1e-6)
    assert model[n:].sum() == pytest.approx(vh[start:].sum(), rel=1e-6)
