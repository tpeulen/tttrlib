# SPDX-License-Identifier: BSD-3-Clause
"""PhotonMLE soft BIFL: the background count of a burst against rate x duration.

The case it exists for: the background pattern is taken from photons between the bursts,
and in a sample with free dye those photons are fluorescence. Then the pattern looks like
the signal, a free gamma trades off against tau, and the fitted gamma (and with it
``r_scatter = (S - gamma B) / (1 - gamma)``) is far too large. With soft BIFL the gamma*N
background photons are Poisson with mean ``background_rate_khz * duration``.

What is pinned:

* the fit is stationary in the joint objective (photon log likelihood minus the prior);
* on bursts whose background looks like fluorescence, soft BIFL brings gamma to the value
  the rate predicts, where a free gamma is biased;
* ``fit_csr`` takes the durations soft BIFL needs and refuses to run without them;
* a zero rate holds gamma at zero; the configuration errors say what is missing.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pytest

tttrlib = pytest.importorskip("tttrlib")
if not hasattr(tttrlib, "PhotonMLE"):
    pytest.skip("tttrlib built without PhotonMLE", allow_module_level=True)

sys.path.insert(0, os.path.dirname(__file__))
import photon_mle_reference as ref  # noqa: E402
from scipy.special import gammaln  # noqa: E402

DT = 0.08
N = 250
PERIOD = 25.0
WINDOW = (20, 240)
GAMMA = 0.15
PHOTONS = 80


def _fluorescence_like_background():
    """Free dye between the bursts: the signal's own lifetime (3.5 ns), nearly unpolarised."""
    t = np.arange(N) * DT
    irf = ref.gaussian_irf(N, DT, 2.0, 0.4, g_vh=0.9).reshape(2, N)
    decay = np.exp(-np.clip(t - 2.0, 0, None) / 3.5) * (t >= 1.6)
    bg = np.vstack([np.convolve(irf[0], decay)[:N], 0.95 * np.convolve(irf[1], decay)[:N]])
    return irf.ravel(), bg.ravel() / bg.sum()


def _bursts(seed=11, n_bursts=200):
    irf, bg = _fluorescence_like_background()
    rng = np.random.default_rng(seed)
    micro, pol, off = [], [], [0]
    for _ in range(n_bursts):
        m, p = ref.simulate_burst(rng, PHOTONS, tau=3.5, rho=1.2, r0=0.38, gamma=GAMMA, irf=irf,
                                  background=bg, window=WINDOW, dt=DT, period=PERIOD, g=1.1)
        micro.append(m); pol.append(p); off.append(off[-1] + PHOTONS)
    return (np.concatenate(micro).astype(np.int32), np.concatenate(pol).astype(np.int8),
            np.array(off, np.int64), irf, bg)


def _model(irf, bg, **extra):
    cfg = ref.config(irf, background=bg, window=WINDOW, x0=[4.0, 0.05, 0.38, 1.0], dt=DT,
                     period=PERIOD, g=1.1, n_threads=1, **extra)
    return tttrlib.PhotonMLE(cfg)


#: 1 ms bursts whose expected background is GAMMA * PHOTONS photons.
RATE_KHZ = GAMMA * PHOTONS


def test_the_prior_pins_gamma_where_the_background_looks_like_the_fluorescence():
    """A free gamma cannot tell free dye from the burst: it scatters from 0 to over 0.4 burst
    by burst (and r_scatter's tail with it). The prior keeps it at the rate's prediction."""
    micro, pol, off, irf, bg = _bursts()
    durations = np.ones(len(off) - 1)
    free = _model(irf, bg).fit_photons(micro, pol, off, durations).columns()
    prior = _model(irf, bg, background_count_prior=True, background_rate_khz=RATE_KHZ).fit_photons(
        micro, pol, off, durations).columns()
    ok = (np.asarray(prior["reason"]) == 0) & (np.asarray(free["reason"]) == 0)
    assert ok.sum() > 0.9 * ok.size
    g_free, g_prior = np.asarray(free["gamma"])[ok], np.asarray(prior["gamma"])[ok]
    spread = lambda v: np.subtract(*np.percentile(v, [90, 10]))  # noqa: E731
    assert spread(g_free) > 0.3                       # the degeneracy this exists for
    assert spread(g_prior) < 0.05
    assert abs(np.median(g_prior) - GAMMA) < 0.02
    r_free, r_prior = np.asarray(free["r_scatter"])[ok], np.asarray(prior["r_scatter"])[ok]
    assert np.percentile(r_prior, 90) < np.percentile(r_free, 90)
    assert np.allclose(np.asarray(prior["expected_background"])[ok], RATE_KHZ)
    assert np.all(np.isnan(np.asarray(free["background_count_nll"])))


def test_the_fit_is_stationary_in_the_joint_objective():
    micro, pol, off, irf, bg = _bursts(n_bursts=1)
    pm = _model(irf, bg, background_count_prior=True, background_rate_khz=RATE_KHZ)
    out = pm.fit_photons(micro, pol, off, np.array([1.0])).columns()
    x = [out[k][0] for k in ("tau", "gamma", "r0", "rho", "sigma")]
    mu = RATE_KHZ * 1.0
    n = len(micro)

    def joint(params):
        k = params[1] * n
        prior = mu - k * np.log(mu) + gammaln(k + 1) - (mu - mu * np.log(mu) + gammaln(mu + 1))
        return pm.log_likelihood(params, micro, pol, True) - prior

    prior = pm.log_likelihood(x, micro, pol, True) - joint(x)
    assert out["background_count_nll"][0] == pytest.approx(prior, rel=1e-6, abs=1e-9)
    assert prior > -0.1                     # zero at gamma N = mu; its minimum is half a photon below
    for i, step in ((0, 1e-4), (1, 1e-5)):
        for sign in (-1, 1):
            y = list(x); y[i] += sign * step
            assert joint(y) <= joint(x) + 1e-6


def test_fit_csr_takes_the_durations_and_refuses_without_them():
    micro, pol, off, irf, bg = _bursts(n_bursts=3)
    indptr, bins, counts = [0], [], []
    for b in range(3):
        cols = micro[off[b]:off[b + 1]].astype(np.int64) + N * pol[off[b]:off[b + 1]].astype(np.int64)
        u, c = np.unique(cols, return_counts=True)
        bins += u.tolist(); counts += c.tolist(); indptr.append(len(bins))
    args = (np.array(indptr, np.int64), np.array(bins, np.int32), np.array(counts, np.int32), N)
    pm = _model(irf, bg, background_count_prior=True, background_rate_khz=RATE_KHZ)
    with pytest.raises(Exception, match="duration"):
        pm.fit_csr(*args)
    csr = pm.fit_csr(*args, durations=np.ones(3)).columns()
    photons = pm.fit_photons(micro, pol, off, np.ones(3)).columns()
    np.testing.assert_allclose(csr["gamma"], photons["gamma"], rtol=1e-3, atol=1e-4)


def test_zero_rate_holds_gamma_at_zero_and_errors_name_what_is_missing():
    micro, pol, off, irf, bg = _bursts(n_bursts=1)
    out = _model(irf, bg, background_count_prior=True, background_rate_khz=0.0).fit_photons(
        micro, pol, off, np.array([1.0])).columns()
    assert out["gamma"][0] == 0.0
    with pytest.raises(Exception, match="background_rate_khz"):
        _model(irf, bg, background_count_prior=True)
    with pytest.raises(Exception, match="choose one"):
        _model(irf, bg, background_count_prior=True, background_rate_khz=1.0, background_duration_likelihood=True)
    with pytest.raises(Exception, match="duration"):
        _model(irf, bg, background_count_prior=True, background_rate_khz=1.0).fit_photons(micro, pol, off)


def test_the_pipeline_hands_each_burst_its_duration():
    """BurstPipeline.photon_mle fits CSR rows: the count prior gets the burst's duration_ms."""
    from test_duration_pipeline import _data

    micro, pol, tttr, cfg = _data()
    cfg = {k: v for k, v in cfg.items() if k != "background_duration_likelihood"}
    cfg.update(background_count_prior=True, convolution_mode="continuous")
    pipe = tttrlib.BurstPipeline(json.dumps(dict(detectors=[dict(name="D", chs=[0, 1], gates=[])],
        windows=[], search=dict(algorithm="sliding_window"), decays=dict(binning=1, n_bins=128),
        features=False, confidence=False)))
    result = pipe.decays(tttr, np.array([0], np.int64), np.array([239], np.int64), 1, 128)
    pipe.photon_mle(result, None, json.dumps(dict(fits=[cfg], fit23_compatible=False, n_threads=1)))
    duration = result.column_view("duration_ms")[0]
    assert result.column_view("pmle|D|expected_background")[0] == pytest.approx(
        cfg["background_rate_khz"] * duration)
    assert np.isfinite(result.column_view("pmle|D|gamma")[0])
