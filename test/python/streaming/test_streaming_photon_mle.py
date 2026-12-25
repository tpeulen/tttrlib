"""Live PhotonMLE consumes the same photons and calibration as the batch fit."""
import json

import numpy as np
import pytest
import tttrlib


def _case(duration=False):
    n, dt = 128, .08
    t = np.arange(n) * dt
    irf = np.exp(-.5 * ((t - 1.5) / .18) ** 2)
    irf = np.r_[irf, irf]; bg = np.ones(2 * n) / (2 * n)
    setup = list(tttrlib.setup_vector("fit23", dt=dt, period=n * dt,
        g_factor=1.0, l1=0., l2=0., soft_bifl_scatter_flag=False, objective="poisson_mle"))
    model = tttrlib.DecayFit2("fit23", setup, irf.tolist())
    problem = tttrlib.DecayFitProblem(2, n, dt)
    problem.irf = tttrlib.VectorDouble(irf.tolist()); problem.background = tttrlib.VectorDouble(bg.tolist())
    curve = np.asarray(model.model_curve([3.5, .2, .38, 1.2], problem))
    sample = np.random.default_rng(71).choice(2 * n, 240, p=curve / curve.sum())
    micro = np.ascontiguousarray(sample % n, dtype=np.int32)
    pol = np.ascontiguousarray(sample // n, dtype=np.int8)
    cfg = dict(dt=dt, period=n * dt, n=n, irf=irf.tolist(), background=bg.tolist(),
               convolution_mode="fit23", rho_mode="perrin", x0=[3., .1, .38, 1.2],
               n_threads=1, background_rate_khz=1., background_duration_likelihood=duration)
    return micro, pol, cfg


@pytest.mark.parametrize("duration", [False, True])
@pytest.mark.parametrize("split", [1, 37, 240])
def test_streaming_photon_fit_matches_batch_across_chunks(duration, split):
    micro, pol, cfg = _case(duration)
    a = tttrlib.StreamingBurstAnalyzer(1e-6, .08e-9)
    a.add_detector("D", [0, 1], [])
    a.set_search(20, 10, .001)
    a.add_photon_mle("D", json.dumps(cfg))
    macro = np.arange(len(micro), dtype=np.uint64) * 10
    for i in range(0, len(micro), split):
        a.push_np(macro[i:i + split], micro[i:i + split], pol[i:i + split])
    a.flush()
    assert a.burst_count() == 1
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    times = np.array([(macro[-1] - macro[0]) * 1e-3], dtype=float)
    result = pm.fit_photons(micro, pol, np.array([0, len(micro)], np.int64),
                            times if duration else None).columns()
    for field, column in (("tau", "PhotonMLE tau (D) (ns)"),
                          ("gamma", "PhotonMLE gamma (D)"),
                          ("rho", "PhotonMLE rho (D) (ns)"),
                          ("reason", "PhotonMLE reason (D)")):
        assert a.last_table_value(column) == pytest.approx(result[field][0], rel=1e-10, abs=1e-10)


def test_from_setup_enables_calibrated_photon_mle_or_reports_missing_irf():
    micro, pol, cfg = _case()
    setup = {"detectors": {"D": {"chs": [0, 1]}}, "windows": {}, "photon_mle": {"D": cfg}}
    a = tttrlib.StreamingBurstAnalyzer.from_setup(setup, "single_color", min_photons=20,
        window_photons=10, window_time=.001, macro_time_resolution=1e-6,
        micro_time_resolution=.08e-9, histograms=False)
    assert a.snapshot()["photon_mle_status"] == "active"
    a.push_np(np.arange(len(micro), dtype=np.uint64) * 10, micro, pol); a.flush()
    assert "PhotonMLE tau (D) (ns)" in a.snapshot()["photon_mle_latest"]
    setup.pop("photon_mle")
    b = tttrlib.StreamingBurstAnalyzer.from_setup(setup, "single_color",
        macro_time_resolution=1e-6, micro_time_resolution=.08e-9, histograms=False)
    assert b.snapshot()["photon_mle_status"] == "awaiting_irf"


def test_online_photon_fit_requires_measured_patterns():
    _, _, cfg = _case()
    a = tttrlib.StreamingBurstAnalyzer(1e-6, .08e-9)
    a.add_detector("D", [0, 1], [])
    del cfg["irf"]
    with pytest.raises((ValueError, RuntimeError)):
        a.add_photon_mle("D", json.dumps(cfg))
    _, _, cfg = _case()
    del cfg["period"]
    with pytest.raises((ValueError, RuntimeError)):
        a.add_photon_mle("D", json.dumps(cfg))


def test_online_calibration_bin_width_must_match_device():
    _micro, _pol, cfg = _case()
    cfg["dt"] *= 2
    setup = {"detectors": {"D": {"chs": [0, 1]}}, "windows": {}, "photon_mle": {"D": cfg}}
    with pytest.raises(ValueError, match="bin width"):
        tttrlib.StreamingBurstAnalyzer.from_setup(setup, "single_color",
            macro_time_resolution=1e-6, micro_time_resolution=.08e-9, histograms=False)


def test_photons_outside_search_channel_are_included_in_the_fit():
    micro, pol, cfg = _case()
    a = tttrlib.StreamingBurstAnalyzer(1e-6, .08e-9)
    a.add_detector("D", [0, 1], [])
    a.set_search(20, 10, .001)
    a.set_search_channels([0])
    a.add_photon_mle("D", json.dumps(cfg))
    macro = np.arange(len(micro), dtype=np.uint64) * 10
    a.push_np(macro, micro, pol); a.flush()
    assert a.burst_count() == 1
    search = np.flatnonzero(pol == 0)
    selected = slice(search[0], search[-1] + 1)
    m, p = micro[selected], pol[selected]
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    expected = pm.fit_photons(m, p, np.array([0, len(m)], np.int64)).columns()
    assert a.last_table_value("PhotonMLE tau (D) (ns)") == pytest.approx(expected["tau"][0], rel=1e-9)


def test_oversized_live_burst_skips_fit_without_losing_analyzed_photons():
    _, _, cfg = _case()
    a = tttrlib.StreamingBurstAnalyzer(1e-6, .08e-9)
    a.add_detector("D", [0, 1], [])
    a.set_search(20, 10, .001)
    a.add_photon_mle("D", json.dumps(cfg))
    n = 200001
    a.push_np(np.arange(n, dtype=np.uint64), np.full(n, 30, np.uint16), np.zeros(n, np.int32))
    a.flush()
    assert a.photon_count() == n
    assert a.burst_count() == 1
    assert np.isnan(a.last_table_value("PhotonMLE tau (D) (ns)"))
    assert a.last_table_value("PhotonMLE reason (D)") == 7
