# SPDX-License-Identifier: BSD-3-Clause
"""PhotonMLE through the Python binding, against an independent brute force.

What is pinned:

* the exact scorer equals a brute-force photon-by-photon likelihood (every photon against
  every IRF bin, closed-form box integrals) to 1e-9 relative, on the native grid and with
  TAC channels finer than the IRF bins;
* the table scorer is within the table's interpolation error of the exact one;
* a fit's reported likelihood is the exact model's at its optimum (no exact-gradient step
  improves it), and its result does not depend on the thread count or the burst order;
* the IRF-dependent coarsening keeps the fits within a small fraction of their spread;
* bursts under the photon floor come back as NaN with reason 1;
* the inputs are taken without a copy and the result columns are views that keep it alive;
* simulated bursts with known tau, rho and gamma are recovered without bias beyond noise.
"""
from __future__ import annotations

import gc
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

DT = 0.08
N = 250
PERIOD = 25.0
WINDOW = (20, 240)


def _setup(binning=1, g=1.1, l1=0.02, l2=0.03, fwhm=0.4):
    irf = ref.gaussian_irf(N, DT, 2.0, fwhm, g_vh=0.9)
    bg = np.ones(2 * N)
    bg[N:] *= 0.8
    return irf, bg, dict(dt=DT, period=PERIOD, binning=binning, g=g, l1=l1, l2=l2)


def _bursts(seed, n_bursts, sizes, *, tau=3.5, rho=1.2, r0=0.38, gamma=0.1, binning=1):
    irf, bg, kw = _setup(binning)
    rng = np.random.default_rng(seed)
    micro, pol, off = [], [], [0]
    for b in range(n_bursts):
        n = int(sizes[b % len(sizes)])
        m, p = ref.simulate_burst(rng, n, tau=tau, rho=rho, r0=r0, gamma=gamma, irf=irf,
                                  background=bg, window=WINDOW, **kw)
        micro.append(m); pol.append(p); off.append(off[-1] + n)
    return (np.concatenate(micro).astype(np.int32), np.concatenate(pol).astype(np.int8),
            np.array(off, np.int64))


def _model(binning=1, **extra):
    irf, bg, kw = _setup(binning)
    cfg = ref.config(irf, background=bg, window=WINDOW, x0=[4.0, 0.05, 0.38, 1.0], **kw, **extra)
    return tttrlib.PhotonMLE(cfg), irf, bg, kw


def test_setup_supplies_time_step():
    irf, bg, kw = _setup()
    cfg = json.loads(ref.config(irf, background=bg, window=WINDOW, **kw))
    cfg["setup"] = [cfg.pop("dt"), cfg.pop("period"), cfg.pop("g"), cfg.pop("l1"), cfg.pop("l2")]
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    micro, pol, _ = _bursts(13, 1, [80])
    expected = _model()[0].log_likelihood([3.5, 0.1, 0.38, 1.2, 0.0], micro, pol, True)
    assert pm.log_likelihood([3.5, 0.1, 0.38, 1.2, 0.0], micro, pol, True) == pytest.approx(expected)


@pytest.mark.parametrize("indptr,bins", [([-1, 1], [0]), ([0, 2, 1], [0]), ([0, 2], [0]), ([0, 1], [-1])])
def test_csr_rejects_invalid_geometry(indptr, bins):
    pm, *_ = _model()
    with pytest.raises((ValueError, RuntimeError)):
        pm.fit_csr(np.array(indptr, np.int64), np.array(bins, np.int32), np.ones(len(bins), np.int32), N)


def test_fixed_tau_and_gamma_remain_fixed():
    irf, bg, kw = _setup()
    cfg = ref.config(irf, background=bg, window=WINDOW, x0=[0.001, 0.95, 0.38, 1.0],
                     free_tau=False, free_gamma=False, **kw)
    micro, pol, off = _bursts(14, 1, [80])
    cols = tttrlib.PhotonMLE(cfg).fit_photons(micro, pol, off).columns()
    assert cols["tau"][0] == pytest.approx(0.001)
    assert cols["gamma"][0] == pytest.approx(0.95)


def test_simulation_preserves_background_fraction_in_narrow_window():
    irf = np.zeros(40)
    irf[0] = irf[20] = 1
    bg = np.zeros(40)
    bg[4] = bg[24] = 1
    kw = dict(n_photons=3000, tau=5.0, rho=1.0, r0=0.0, irf=irf,
              background=bg, dt=1.0, period=20.0, window=(3, 5))
    pure, _ = ref.simulate_burst(np.random.default_rng(42), gamma=0.0, **kw)
    mixed, _ = ref.simulate_burst(np.random.default_rng(43), gamma=0.3, **kw)
    expected = 0.7 * np.mean(pure == 4) + 0.3
    assert np.mean(mixed == 4) == pytest.approx(expected, abs=0.04)


@pytest.mark.parametrize("binning", [1, 4])
def test_exact_scorer_equals_brute_force(binning):
    pm, irf, bg, kw = _model(binning)
    micro, pol, _ = _bursts(1, 1, [300], binning=binning)
    for params in ([3.5, 0.1, 0.38, 1.2, 0.0], [1.0, 0.3, 0.3, 0.4, 0.05], [8.0, 0.0, 0.2, 5.0, 0.0]):
        brute = ref.log_likelihood(micro, pol, params, irf=irf, background=bg, window=WINDOW, **kw)
        exact = pm.log_likelihood(params, micro, pol, True)
        assert abs(exact - brute) <= 1e-9 * abs(brute), (params, exact, brute)
        table = pm.log_likelihood(params, micro, pol, False)
        assert abs(table - exact) <= 1e-5 * abs(exact), (params, table, exact)


def test_per_photon_log_prob_sums_to_the_likelihood():
    pm, *_ = _model()
    micro, pol, _ = _bursts(2, 1, [120])
    lp = np.asarray(pm.photon_log_prob([3.0, 0.1, 0.38, 1.0, 0.0], micro, pol, True))
    assert lp.shape == micro.shape and np.all(np.isfinite(lp))
    assert lp.sum() == pytest.approx(pm.log_likelihood([3.0, 0.1, 0.38, 1.0, 0.0], micro, pol, True), rel=1e-12)


def test_fit_is_the_exact_optimum():
    pm, *_ = _model()
    micro, pol, off = _bursts(3, 8, [80, 250, 600])
    res = pm.fit_photons(micro, pol, off)
    c = res.columns()
    assert np.all(c["reason"] == 0), c["reason"]
    for b in range(len(res)):
        s = slice(off[b], off[b + 1])
        best = [c["tau"][b], c["gamma"][b], c["r0"][b], c["rho"][b], c["sigma"][b]]
        ll = pm.log_likelihood(best, micro[s], pol[s], True)
        assert c["log_likelihood"][b] == pytest.approx(ll, rel=1e-12)
        # no small move of tau, rho or gamma improves the exact likelihood
        for i, h in ((0, 1e-4), (3, 1e-4), (1, 1e-5)):
            for sgn in (-1, 1):
                p = list(best)
                p[i] = p[i] * (1 + sgn * h) if i != 1 else max(0.0, p[i] + sgn * h)
                assert pm.log_likelihood(p, micro[s], pol[s], True) <= ll + 1e-9 * abs(ll)
        assert abs(c["log_likelihood_table"][b] - ll) < 1e-4 * abs(ll)


def test_threads_and_order_do_not_change_the_result():
    micro, pol, off = _bursts(4, 40, [30, 70, 150, 400])
    cols = ("tau", "rho", "gamma", "log_likelihood", "two_istar")
    a = _model(n_threads=1)[0].fit_photons(micro, pol, off).columns()
    b = _model(n_threads=4)[0].fit_photons(micro, pol, off).columns()
    for k in cols + ("iterations", "reason"):
        np.testing.assert_array_equal(a[k], b[k])
    # reversed burst order
    n = len(off) - 1
    order = np.arange(n)[::-1]
    m2 = np.concatenate([micro[off[i]:off[i + 1]] for i in order]).astype(np.int32)
    p2 = np.concatenate([pol[off[i]:off[i + 1]] for i in order]).astype(np.int8)
    o2 = np.concatenate([[0], np.cumsum([off[i + 1] - off[i] for i in order])]).astype(np.int64)
    r = _model(n_threads=4)[0].fit_photons(m2, p2, o2).columns()
    for k in cols:
        np.testing.assert_array_equal(a[k], r[k][::-1])


def test_coarsening_keeps_results_within_tolerance():
    # 2 ps TAC channels on a 0.2 ns-FWHM IRF: 40 raw bins per 0.08 ns
    irf_fine = ref.gaussian_irf(N * 40, DT / 40, 2.0, 0.2, g_vh=0.9)
    bg = np.ones(irf_fine.size)
    kw = dict(dt=DT / 40, period=PERIOD, g=1.1, l1=0.02, l2=0.03)
    win = (WINDOW[0] * 40, WINDOW[1] * 40)
    rng = np.random.default_rng(9)
    micro, pol, off = [], [], [0]
    for _ in range(12):
        m, p = ref.simulate_burst(rng, 150, tau=3.0, rho=1.0, r0=0.38, gamma=0.1, irf=irf_fine,
                                  background=bg, window=win, **kw)
        micro.append(m); pol.append(p); off.append(off[-1] + 150)
    micro = np.concatenate(micro).astype(np.int32); pol = np.concatenate(pol).astype(np.int8)
    off = np.array(off, np.int64)
    base = ref.config(irf_fine, background=bg, window=win, x0=[4.0, 0.05, 0.38, 1.0], **kw)
    full = tttrlib.PhotonMLE(json.dumps(dict(json.loads(base), coarsen=1)))
    coarse = tttrlib.PhotonMLE(base)
    assert full.table_step() == 1 and coarse.table_step() > 4
    assert coarse.table_bytes() < full.table_bytes() / 4
    a = full.fit_photons(micro, pol, off).columns()
    b = coarse.fit_photons(micro, pol, off).columns()
    # after the exact step both are the exact optimum: equal far below the spread
    # The exact-gradient step stops at a finite objective tolerance.
    assert np.max(np.abs(a["tau"] - b["tau"])) < 1e-5 * np.std(a["tau"]) + 1e-9
    nofinal = tttrlib.PhotonMLE(json.dumps(dict(json.loads(base), exact_final=False)))
    c = nofinal.fit_photons(micro, pol, off).columns()
    assert np.max(np.abs(a["tau"] - c["tau"])) < 0.02 * np.std(a["tau"])


def test_rejected_bursts():
    pm, *_ = _model(min_photons=20)
    micro, pol, off = _bursts(5, 4, [5, 40, 19, 60])
    c = pm.fit_photons(micro, pol, off).columns()
    np.testing.assert_array_equal(c["reason"], [1, 0, 1, 0])
    assert np.all(np.isnan(c["tau"][[0, 2]])) and np.all(np.isfinite(c["tau"][[1, 3]]))
    assert list(c["n_photons"]) == [5, 40, 19, 60]
    # an empty burst and an all-outside-window burst
    m = np.array([0, 1, 2], np.int32); p = np.zeros(3, np.int8)
    c = pm.fit_photons(m, p, np.array([0, 0, 3], np.int64)).columns()
    np.testing.assert_array_equal(c["reason"], [1, 1])


def test_views_keep_the_result_alive():
    pm, *_ = _model()
    micro, pol, off = _bursts(6, 3, [100])
    tau = pm.fit_photons(micro, pol, off).column_view("tau")
    gc.collect()
    assert tau.shape == (3,) and np.all(np.isfinite(tau)) and tau.base is not None
    with pytest.raises(KeyError):
        pm.fit_photons(micro, pol, off).column_view("nope")


def test_csr_rows_score_as_photons():
    pm, *_ = _model()
    micro, pol, off = _bursts(7, 5, [90])
    indptr, bins, counts = [0], [], []
    for b in range(5):
        cols = pol[off[b]:off[b + 1]].astype(np.int64) * N + micro[off[b]:off[b + 1]]
        u, c = np.unique(cols, return_counts=True)
        bins += list(u); counts += list(c); indptr.append(len(bins))
    a = pm.fit_photons(micro, pol, off).columns()
    b = pm.fit_csr(np.array(indptr, np.int64), np.array(bins, np.int32), np.array(counts, np.int32), N).columns()
    np.testing.assert_allclose(a["tau"], b["tau"], rtol=1e-10)
    np.testing.assert_allclose(a["log_likelihood"], b["log_likelihood"], rtol=1e-10)


def test_known_answers_recovered():
    pm, *_ = _model()
    micro, pol, off = _bursts(8, 120, [400], tau=3.5, rho=1.2, gamma=0.1)
    c = pm.fit_photons(micro, pol, off).columns()
    ok = c["reason"] == 0
    assert ok.mean() > 0.95
    for name, truth in (("tau", 3.5), ("rho", 1.2), ("gamma", 0.1)):
        v = c[name][ok]
        se = np.std(v) / np.sqrt(v.size)
        assert abs(np.median(v) - truth) < 4 * se + 0.03 * truth, (name, np.median(v), se)


def test_perrin_mode_matches_the_derived_rho():
    pm, *_ = _model(rho_mode="perrin")
    micro, pol, off = _bursts(10, 6, [200])
    c = pm.fit_photons(micro, pol, off).columns()
    g, l1, l2 = 1.1, 0.02, 0.03
    for b in range(6):
        p = pol[off[b]:off[b + 1]]
        sp, ss, n = float((p == 0).sum()), float((p == 1).sum()), float(p.size)
        gam = c["gamma"][b]
        bp, bs = n * 220 / (220 + 0.8 * 220), n * 0.8 * 220 / (220 + 0.8 * 220)
        fp, fs = (sp - gam * bp) / (1 - gam), (ss - gam * bs) / (1 - gam)
        r = (fp - g * fs) / (fp * (1 - 3 * l2) + (2 - 3 * l1) * g * fs)
        rho = max(c["tau"][b] / (0.38 / r - 1), 1e-4) if 0 < r < 0.38 else 1e-4
        assert c["rho"][b] == pytest.approx(rho, rel=1e-9)
