"""Duration-aware background likelihood through standalone and fused APIs."""
import json

import numpy as np
import pytest
import tttrlib


def _data():
    n, dt = 128, .08
    t = np.arange(n) * dt
    irf = np.exp(-.5 * ((t - 1.5) / .18) ** 2)
    irf = np.r_[irf, irf]
    bg = np.ones(2 * n) / (2 * n)
    fit = tttrlib.DecayFit2("fit23", list(tttrlib.setup_vector("fit23", dt=dt,
        period=n * dt, g_factor=1.0, l1=0., l2=0., soft_bifl_scatter_flag=False,
        objective="poisson_mle")), irf.tolist())
    problem = tttrlib.DecayFitProblem(2, n, dt)
    problem.irf = tttrlib.VectorDouble(irf.tolist())
    problem.background = tttrlib.VectorDouble(bg.tolist())
    curve = np.asarray(fit.model_curve([3.5, .2, .38, 1.2], problem))
    sample = np.random.default_rng(812).choice(2 * n, 240, p=curve / curve.sum())
    micro = np.ascontiguousarray(sample % n, dtype=np.int32)
    pol = np.ascontiguousarray(sample // n, dtype=np.int8)
    tttr = tttrlib.TTTR()
    tttr.append_events(np.arange(240, dtype=np.uint64) * 100, micro.astype(np.uint16),
                       pol, np.zeros_like(pol), False, 0)
    tttr.header.set_macro_time_resolution(1e-6)
    cfg = dict(model="photonmle", detector="D", channels=[0, 1], n=n, dt=dt,
               period=n * dt, irf=irf.tolist(), background=bg.tolist(),
               convolution_mode="fit23", rho_mode="fixed", x0=[3., .1, .38, 1.2],
               background_rate_khz=1., background_duration_likelihood=True, n_threads=1)
    return micro, pol, tttr, cfg


def test_duration_likelihood_is_stationary_and_reported_separately():
    micro, pol, _, cfg = _data()
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    duration = 23.9
    out = pm.fit_photons(micro, pol, np.array([0, len(micro)], np.int64),
                         np.array([duration])).columns()
    x = [out[k][0] for k in ("tau", "gamma", "r0", "rho", "sigma")]
    expected_bg = cfg["background_rate_khz"] * duration
    intervals = len(micro) - 1
    def joint(params):
        ll = pm.log_likelihood(params, micro, pol, True)
        total = expected_bg / params[1]
        return ll - (total - intervals - intervals * np.log(total / intervals))
    assert out["log_likelihood_joint"][0] == pytest.approx(joint(x), rel=1e-10)
    assert out["duration_nll"][0] >= 0
    for i, step in ((0, 1e-4), (1, 1e-5)):
        for sign in (-1, 1):
            y = list(x); y[i] += sign * step
            assert joint(y) <= joint(x) + 1e-6


def test_burst_pipeline_uses_selected_photon_duration():
    micro, pol, tttr, cfg = _data()
    offsets = np.array([0, len(micro)], np.int64)
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    expected = pm.fit_photons(micro, pol, offsets, np.array([23.9])).columns()
    p = tttrlib.BurstPipeline(json.dumps(dict(detectors=[dict(name="D", chs=[0, 1], gates=[])],
        windows=[], search=dict(algorithm="sliding_window"), decays=dict(binning=1, n_bins=128),
        features=False, confidence=False)))
    result = p.decays(tttr, np.array([0], np.int64), np.array([239], np.int64), 1, 128)
    p.photon_mle(result, tttr, json.dumps(dict(fits=[cfg], fit23_compatible=False, n_threads=1)))
    for name in ("tau", "gamma", "rho", "duration_nll", "log_likelihood_joint"):
        assert result.column_view("pmle|D|" + name)[0] == pytest.approx(expected[name][0], rel=1e-10, abs=1e-10)


def test_duration_likelihood_requires_timing_and_rate():
    micro, pol, _, cfg = _data()
    with pytest.raises((ValueError, RuntimeError)):
        tttrlib.PhotonMLE(json.dumps({k: v for k, v in cfg.items() if k != "background_rate_khz"}))
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    with pytest.raises((ValueError, RuntimeError)):
        pm.fit_photons(micro, pol, np.array([0, len(micro)], np.int64))
    with pytest.raises((ValueError, RuntimeError)):
        pm.fit_csr(np.array([0, 1], np.int64), np.array([1], np.int32), np.array([1], np.int32), 128)
    with pytest.raises((ValueError, RuntimeError)):
        tttrlib.PhotonMLE(json.dumps(dict(cfg, link=[0, -1, -1, -1])))


def test_zero_background_rate_holds_fraction_at_zero():
    micro, pol, _, cfg = _data()
    cfg["background_rate_khz"] = 0.0
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    out = pm.fit_photons(micro, pol, np.array([0, len(micro)], np.int64),
                         np.array([23.9])).columns()
    assert out["gamma"][0] == 0.0
    assert out["duration_nll"][0] == 0.0


def test_unselected_endpoint_photons_do_not_extend_duration():
    micro, pol, _, cfg = _data()
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    expected = pm.fit_photons(micro, pol, np.array([0, len(micro)], np.int64),
                              np.array([23.9])).columns()
    tttr = tttrlib.TTTR()
    times = np.r_[np.uint64(0), np.arange(240, dtype=np.uint64) * 100 + 100, np.uint64(30000)]
    route = np.r_[np.int8(2), pol, np.int8(2)]
    mt = np.r_[np.uint16(0), micro.astype(np.uint16), np.uint16(0)]
    tttr.append_events(times, mt, route, np.zeros_like(route), False, 0)
    tttr.header.set_macro_time_resolution(1e-6)
    out = pm.fit_tttr(tttr, np.array([0], np.int64), np.array([241], np.int64)).columns()
    for name in ("tau", "gamma", "duration_nll", "log_likelihood_joint"):
        assert out[name][0] == pytest.approx(expected[name][0], rel=1e-10, abs=1e-10)


def test_duration_model_is_normalized_over_detector_windows():
    _micro, _pol, _tttr, cfg = _data()
    cfg.update(sb=12, eb=100, vh_sb=20, vh_eb=110)
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    micro = np.tile(np.arange(128, dtype=np.int32), 2)
    pol = np.repeat(np.arange(2, dtype=np.int8), 128)
    for gamma in (0.0, .2, .8):
        lp = np.asarray(pm.photon_log_prob([3.0, gamma, .38, 1.2, 0.0], micro, pol, True))
        assert np.exp(lp[np.isfinite(lp)]).sum() == pytest.approx(1.0, rel=1e-10)
        tab = np.asarray(pm.photon_log_prob([3.0, gamma, .38, 1.2, 0.0], micro, pol, False))
        assert np.exp(tab[np.isfinite(tab)]).sum() == pytest.approx(1.0, rel=1e-10)


def test_duration_fit_statistic_uses_selected_windows():
    micro, pol, _tttr, cfg = _data()
    cfg.update(sb=12, eb=100, vh_sb=20, vh_eb=110)
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    out = pm.fit_photons(micro, pol, np.array([0, len(micro)], np.int64),
                         np.array([23.9])).columns()
    x = [out[k][0] for k in ("tau", "gamma", "r0", "rho", "sigma")]
    all_micro = np.tile(np.arange(128, dtype=np.int32), 2)
    all_pol = np.repeat(np.arange(2, dtype=np.int8), 128)
    probability = np.exp(np.asarray(pm.photon_log_prob(x, all_micro, all_pol, True)))
    selected = np.isfinite(probability)
    counts = np.bincount(pol.astype(np.int32) * 128 + micro, minlength=256)
    occupied = selected & (counts > 0)
    predicted = np.nansum(counts[selected]) * probability[occupied]
    expected = -np.sum(counts[occupied] * np.log(predicted / counts[occupied])) / 128
    assert out["two_istar"][0] == pytest.approx(expected, rel=1e-10, abs=1e-10)
