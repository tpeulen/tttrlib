# SPDX-License-Identifier: BSD-3-Clause
"""Fit23 soft BIFL with an expected background count per burst.

The legacy soft-BIFL term `Bexp ln Bexp - lnGamma(Bexp + 1)` (`Bexp = gamma B`, B the
background pattern's sum) is no prior on the background count: with the area-normalised
pattern ChiSurf passes, B = 1 and the term weighs one photon; with a real count for B it
pushes gamma up (B = 0.15 N gave gamma 0.19-0.55). `DecayFitProblem.background_count` (the
pipeline's `background_counts`, one per burst) turns it into a Poisson prior on the decay's
background photons, `gamma N` ~ Poisson(mu).

Pinned: without a count nothing changes; with one, gamma follows mu / N; the pipeline checks
the count's length.
"""
from __future__ import annotations

import json

import numpy as np
import pytest

tttrlib = pytest.importorskip("tttrlib")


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


def _fits(soft_bifl=True):
    pipe, result, _tttr, entry = _case((0, 128), 0, "poisson_mle", soft_bifl)
    bg = np.asarray(entry["background"])
    entry["background"] = (bg / bg.sum()).tolist()      # area-normalised, as ChiSurf hands it
    n = np.asarray(result.column_view("n_photons"), dtype=float)

    def gamma(**extra):
        pipe.fit(result, json.dumps({"fits": [dict(entry, **extra)], "n_threads": 1}))
        return np.asarray(result.column_view("fit|D|x|1"), dtype=float).copy()

    return gamma, n


def test_without_a_count_the_legacy_term_is_unchanged():
    gamma, n = _fits()
    np.testing.assert_array_equal(gamma(), gamma(background_counts=[0.0] * n.size))


@pytest.mark.parametrize("fraction", [0.05, 0.15, 0.30])
def test_with_a_count_gamma_follows_the_expected_background(fraction):
    gamma, n = _fits()
    free = gamma()[1:]
    held = gamma(background_counts=(fraction * n).tolist())[1:]  # burst 0 is under the floor
    assert abs(np.median(held) - fraction) < 0.03
    assert np.subtract(*np.percentile(held, [90, 10])) < np.subtract(*np.percentile(free, [90, 10]))


def test_the_count_needs_soft_bifl_and_one_value_per_burst():
    gamma, n = _fits(soft_bifl=False)
    np.testing.assert_array_equal(gamma(), gamma(background_counts=(0.15 * n).tolist()))
    with pytest.raises(Exception, match="one expected background count per burst"):
        gamma(background_counts=[1.0])


def test_the_problem_carries_the_count():
    problem = tttrlib.DecayFitProblem(2, 8, 0.1)
    assert problem.background_count == 0.0
    problem.background_count = 12.5
    assert problem.background_count == 12.5
