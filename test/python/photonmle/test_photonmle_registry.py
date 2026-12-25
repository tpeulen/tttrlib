"""The registered decay model fits with PhotonMLE rather than a fit23 alias."""
import json

import numpy as np
import pytest
import tttrlib


def test_registered_model_fits_the_same_sparse_photons():
    assert tttrlib.decay_fit_is_registered("photonmle")
    assert list(tttrlib.decay_fit_parameter_names("photonmle")) == ["tau", "gamma", "r0", "rho"]
    n, dt = 128, .08
    t = np.arange(n) * dt
    irf = np.exp(-.5 * ((t - 1.2) / .18) ** 2)
    irfs = np.r_[irf, irf]; bg = np.ones(2 * n) / (2 * n)
    setup = list(tttrlib.setup_vector("photonmle", dt=dt, period=n * dt,
        g_factor=1.2, l1=.02, l2=.03, soft_bifl_scatter_flag=False, objective="poisson_mle"))
    model = tttrlib.DecayFit2("photonmle", setup, irfs.tolist())
    problem = tttrlib.DecayFitProblem(2, n, dt)
    problem.irf = tttrlib.VectorDouble(irfs.tolist()); problem.background = tttrlib.VectorDouble(bg.tolist())
    shape = np.asarray(model.model_curve([3.5, .1, .38, 1.2], problem)); shape /= shape.sum()
    samples = np.random.default_rng(812).choice(2 * n, 200, p=shape)
    counts = np.bincount(samples, minlength=2 * n)
    problem.data = tttrlib.VectorDouble(counts.astype(float).tolist())
    links = [0, 0, -1, 0]
    result = model.fit([3.0, .1, .38, 1.2], tttrlib.DecayFitConstraints(tttrlib.VectorInt32(links)), problem)
    cfg = dict(convolution_mode="fit23", setup=setup, dt=dt, n=n, irf=irfs.tolist(),
               background=bg.tolist(), x0=[3.0, .1, .38, 1.2], link=links,
               free_r0=False, rho_mode="perrin", n_threads=1)
    direct = tttrlib.PhotonMLE(json.dumps(cfg)).fit_photons(
        np.ascontiguousarray(samples % n, dtype=np.int32), np.ascontiguousarray(samples // n, dtype=np.int8),
        np.array([0, len(samples)], np.int64)).columns()
    for i, name in enumerate(("tau", "gamma", "r0", "rho")):
        assert result.parameters[i] == pytest.approx(direct[name][0], rel=1e-8, abs=1e-8)


def test_registered_model_rejects_unsupported_objectives():
    setup = list(tttrlib.setup_vector("photonmle", dt=.08, period=10.24,
        g_factor=1., l1=0., l2=0., soft_bifl_scatter_flag=True, objective="poisson_mle"))
    irf = np.ones(256)
    fit = tttrlib.DecayFit2("photonmle", setup, irf.tolist())
    p = tttrlib.DecayFitProblem(2, 128, .08)
    p.irf = tttrlib.VectorDouble(irf.tolist()); p.background = tttrlib.VectorDouble((irf / irf.sum()).tolist())
    p.data = tttrlib.VectorDouble(np.ones(256).tolist())
    with pytest.raises((ValueError, RuntimeError)):
        fit.fit([3., .1, .38, 1.2], tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, 0, -1, 0])), p)
