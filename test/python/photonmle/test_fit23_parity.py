# SPDX-License-Identifier: BSD-3-Clause
"""Fit23 compatibility on the same photons, gates, and background pattern."""
import json

import numpy as np
import pytest

tttrlib = pytest.importorskip("tttrlib")
if not hasattr(tttrlib, "PhotonMLE") or not hasattr(tttrlib.BurstPipeline, "photon_mle"):
    pytest.skip("tttrlib built without PhotonMLE", allow_module_level=True)


def _case(window, shift, objective, soft_bifl, *, n_bursts=12, mirror=False):
    n = 128
    dt = 0.08
    rng = np.random.default_rng(124)
    micro, channels, starts, ends = [], [], [], []
    for i in range(n_bursts):
        count = 3 if i == 0 else 160 + 11 * i
        starts.append(len(micro))
        for _ in range(count):
            ch = int(rng.random() < (0.4 + 0.1 * (i % 2)))
            if rng.random() < (0.08 + 0.01 * i):
                mt = rng.integers(window[0], window[1])
            else:
                mt = min(n - 1, window[0] + 4 + int(rng.exponential(20 + i)))
            micro.append(mt)
            channels.append(ch)
        ends.append(len(micro) - 1)
    micro = np.array(micro, np.uint16)
    channels = np.array(channels, np.int8)
    if mirror:
        channels[:] = 0
    tttr = tttrlib.TTTR()
    tttr.append_events(np.arange(len(micro), dtype=np.uint64), micro, channels,
                       np.zeros_like(channels), False, 0)
    tttr.header.set_micro_time_resolution(dt * 1e-9)
    tttr.header.set_macro_time_resolution(40e-9)
    tttr.header.set_number_of_micro_time_channels(n)
    config = {"detectors": [{"name": "D", "chs": [0] if mirror else [0, 1], "gates": []}],
              "windows": [], "search": {"algorithm": "sliding_window"},
              "decays": {"binning": 1, "n_bins": n},
              "features": False, "confidence": False}
    pipe = tttrlib.BurstPipeline(json.dumps(config))
    result = pipe.decays(tttr, np.array(starts, np.int64), np.array(ends, np.int64), 1, n)
    irf = np.zeros(2 * n)
    center = window[0] + 3
    irf[center:center + 4] = [0.2, 1.0, 0.7, 0.1]
    irf[n + center:n + center + 4] = [0.1, 0.8, 0.9, 0.2]
    # Unequal polarized patterns make correct background subtraction observable.
    background = np.concatenate([np.linspace(0.5, 2, n), np.linspace(1.5, 0.3, n)])
    setup = list(tttrlib.setup_vector("fit23", dt=dt, period=n * dt, g_factor=1.2,
                                      l1=0.02, l2=0.03,
                                      soft_bifl_scatter_flag=soft_bifl, objective=objective))
    entry = {"detector": "D", "model": "fit23", "n": n, "dt": dt,
             "setup": setup, "irf": irf.tolist(), "background": background.tolist(),
             "x0": [3.0, 0.15, 0.38, 1.2], "link": [0, 0, -1, 0],
             "sb": window[0], "eb": window[1], "vh_sb": window[0], "vh_eb": window[1],
             "fit_start": window[0], "fit_stop": n, "shift": shift, "min_photons": 10,
             "mirror": mirror,
             "converged_index": list(tttrlib.result_names("fit23")).index("converged")}
    return pipe, result, tttr, entry


@pytest.mark.parametrize("objective,soft_bifl", [
    ("p2s_mle", False), ("poisson_mle", False), ("poisson_mle", True),
])
@pytest.mark.parametrize("window,shift", [((0, 128), 0), ((28, 115), 3), ((65, 128), -2)])
@pytest.mark.parametrize("source", ["photons", "csr"])
def test_fit23_compatible_matches_fit23(objective, soft_bifl, window, shift, source):
    pipe, result, tttr, entry = _case(window, shift, objective, soft_bifl)
    pipe.fit(result, json.dumps({"fits": [entry], "n_threads": 1}))
    names = list(tttrlib.result_names("fit23"))
    pairs = [("tau", "x|0"), ("gamma", "x|1"), ("r0", "x|2"),
             ("rho", "x|3"), ("two_istar", "objective"), ("reason", "reason"),
             ("n_vv", "ng_p"), ("n_vh", "ng_s"),
             ("r_scatter", "r|" + str(names.index("r_scatter"))),
             ("r_experimental", "r|" + str(names.index("r_experimental")))]
    expected = {pm: np.array(result.column_view("fit|D|" + fit)) for pm, fit in pairs}
    cfg = {"fits": [entry], "fit23_compatible": True, "n_threads": 1}
    pipe.photon_mle(result, tttr if source == "photons" else None, json.dumps(cfg))

    # Include rejected low-count bursts: the count/reason contract must match too.
    for pm, _ in pairs:
        actual = np.asarray(result.column_view("pmle|D|" + pm))
        np.testing.assert_allclose(actual, expected[pm], rtol=1e-7, atol=1e-8, equal_nan=True,
                                   err_msg=f"{objective}, soft_bifl={soft_bifl}, {window}, {shift}, {source}, {pm}")
    assert result.column_view("pmle|D|reason")[0] == 1
    assert result.stats()["photon_mle_backend"] == "fit23_compatibility"


def test_fit23_entries_default_to_compatibility_and_experimental_scorer_is_opt_in():
    pipe, result, tttr, entry = _case((28, 115), 0, "p2s_mle", False)
    pipe.fit(result, json.dumps({"fits": [entry], "n_threads": 1}))
    original = np.array(result.column_view("fit|D|x|0"))
    pipe.photon_mle(result, tttr, json.dumps({"fits": [entry], "n_threads": 1}))
    np.testing.assert_allclose(original, result.column_view("pmle|D|tau"), equal_nan=True)
    assert result.stats()["photon_mle_backend"] == "fit23_compatibility"
    pipe.photon_mle(result, tttr, json.dumps({"fits": [entry], "n_threads": 1,
                                              "fit23_compatible": False}))
    photon = np.asarray(result.column_view("pmle|D|tau"))
    # The explicitly selected experimental likelihood is not fit23.
    assert np.nanmax(np.abs(original - photon)) > 1e-4


def test_per_burst_backgrounds_match_fit23():
    pipe, result, tttr, entry = _case((28, 115), 0, "p2s_mle", True)
    pipe.fit(result, json.dumps({"fits": [entry], "n_threads": 1}))
    without = np.array(result.column_view("fit|D|x|0"))
    base = np.array(entry["background"])
    # Vary shape to exercise the supplied per-burst background patterns.
    ramp = np.linspace(0.2, 2.0, base.size)
    rows = np.ascontiguousarray([base * (ramp if i % 2 else ramp[::-1])
                                 for i in range(result.n_bursts())], dtype=np.float64)
    pipe.set_burst_backgrounds(0, rows)
    pipe.fit(result, json.dumps({"fits": [entry], "n_threads": 1}))
    reference = np.array(result.column_view("fit|D|x|0"))
    assert np.nanmax(np.abs(reference - without)) > 1e-5
    pairs = [("tau", "x|0"), ("gamma", "x|1"), ("rho", "x|3"),
             ("two_istar", "objective"), ("reason", "reason")]
    expected = {pm: np.array(result.column_view("fit|D|" + fit)) for pm, fit in pairs}
    pipe.photon_mle(result, tttr, json.dumps({"fits": [entry], "fit23_compatible": True, "n_threads": 1}))
    for pm, _ in pairs:
        np.testing.assert_allclose(result.column_view("pmle|D|" + pm),
                                   expected[pm],
                                   rtol=1e-7, atol=1e-8, equal_nan=True)


def test_single_channel_mirroring_matches_fit23():
    pipe, result, tttr, entry = _case((28, 115), 0, "p2s_mle", False, mirror=True)
    pipe.fit(result, json.dumps({"fits": [entry], "n_threads": 1}))
    pairs = [("tau", "x|0"), ("gamma", "x|1"), ("rho", "x|3"),
             ("two_istar", "objective"), ("reason", "reason"), ("n_vh", "ng_s")]
    expected = {pm: np.array(result.column_view("fit|D|" + fit)) for pm, fit in pairs}
    pipe.photon_mle(result, tttr, json.dumps({"fits": [entry], "fit23_compatible": True, "n_threads": 1}))
    for pm, _ in pairs:
        np.testing.assert_allclose(result.column_view("pmle|D|" + pm), expected[pm],
                                   rtol=1e-7, atol=1e-8, equal_nan=True)
