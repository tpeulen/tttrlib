"""Scalar lifetime observations do not introduce polarization information."""
import json

import numpy as np
import pytest
import tttrlib


def _case():
    n, dt = 128, .08
    prompt = np.exp(-.5 * ((np.arange(n) - 12) / 1.7) ** 2)
    prompt /= prompt.sum()
    bg = np.ones(n) / n
    cfg = dict(n=n, dt=dt, period=n * dt, irf=prompt.tolist(), background=bg.tolist(),
               polarization_resolved=False, convolution_mode="fit23", conditional_window=True,
               channels=[0], x0=[2., .1, .38, 1.], rho_mode="fit", free_r0=True, n_threads=1)
    forward = tttrlib.DecayFit2("fit23", tttrlib.setup_vector("fit23", dt=dt, period=n * dt),
                              np.r_[prompt, prompt].tolist())
    p = tttrlib.DecayFitProblem(2, n, dt)
    p.irf = tttrlib.VectorDouble(np.r_[prompt, prompt].tolist())
    p.background = tttrlib.VectorDouble((np.r_[bg, bg] / 2).tolist())
    curve = np.asarray(forward.model_curve([2.8, .15, 0., 1.], p)).reshape(2, n).sum(axis=0)
    return cfg, curve / curve.sum()


def test_scalar_emissions_are_the_scalar_convolved_decay():
    cfg, curve = _case()
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    micro = np.arange(cfg["n"], dtype=np.int32)
    pol = np.zeros(len(micro), np.int8)
    actual = pm.photon_log_prob([2.8, .15, .51, 41.], micro, pol, True)
    np.testing.assert_allclose(np.exp(actual), curve, rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(pm.photon_log_prob([2.8, .15, np.nan, np.nan], micro, pol, True),
                               actual, rtol=1e-12)


def test_scalar_fit_ignores_anisotropy_and_instrument_polarization_factors():
    cfg, curve = _case()
    micro = np.random.default_rng(11).choice(len(curve), 50_000, p=curve).astype(np.int32)
    pol = np.zeros(len(micro), np.int8)
    offsets = np.array([0, len(micro)], np.int64)
    outputs = []
    for corrections in ({}, dict(g=3.2, l1=.2, l2=.1, x0=[2., .1, -.1, 80.])):
        pm = tttrlib.PhotonMLE(json.dumps(dict(cfg, **corrections)))
        outputs.append(pm.fit_photons(micro, pol, offsets).columns())
    assert outputs[0]["tau"][0] == pytest.approx(2.8, rel=.03)
    assert outputs[0]["gamma"][0] == pytest.approx(.15, abs=.015)
    assert outputs[0]["n_photons"][0] == len(micro)
    for name in ("r0", "rho", "r", "r_scatter", "r_experimental"):
        assert np.isnan(outputs[0][name][0])
    for name in ("tau", "gamma", "log_likelihood"):
        np.testing.assert_allclose(outputs[0][name], outputs[1][name], rtol=1e-11, atol=1e-11)


def test_registered_model_accepts_a_single_physical_channel():
    cfg, curve = _case()
    n = cfg['n']
    setup = list(tttrlib.setup_vector('photonmle', dt=cfg['dt'], period=cfg['period'], g_factor=2.4, soft_bifl_scatter_flag=False))
    fit = tttrlib.DecayFit2('photonmle', setup, cfg['irf'])
    p = tttrlib.DecayFitProblem(1, n, cfg['dt'])
    p.irf = tttrlib.VectorDouble(cfg['irf'])
    p.background = tttrlib.VectorDouble(cfg['background'])
    p.data = tttrlib.VectorDouble(np.random.default_rng(6).multinomial(50_000, curve).astype(float).tolist())
    constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, 0, -1, -1]))
    out = fit.fit([2., .1, .4, 1.2], constraints, p)
    assert out.parameters[0] == pytest.approx(2.8, rel=.03)
    assert len(p.model) == n
    assert np.asarray(p.model).sum() == pytest.approx(50_000)
    assert np.isnan(out.parameters[2]) and np.isnan(out.parameters[3])
