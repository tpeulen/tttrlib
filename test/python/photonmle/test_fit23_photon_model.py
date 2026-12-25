# SPDX-License-Identifier: BSD-3-Clause
"""Per-photon fit23 emission values against DecayFit2's dense forward model."""
import json

import numpy as np
import pytest

tttrlib = pytest.importorskip("tttrlib")
if not hasattr(tttrlib, "PhotonMLE"):
    pytest.skip("tttrlib built without PhotonMLE", allow_module_level=True)


def _model(n, dt, period, bg_scale=1.0, *, window=(0, None), vh_window=None, stop=-1, du=0.05):
    t = np.arange(n, dtype=float)
    # Deliberately distinct polarized responses and background shapes.
    irf = np.concatenate([np.exp(-0.5 * ((t - 0.16 * n) / (0.025 * n)) ** 2),
                          0.73 * np.exp(-0.5 * ((t - 0.19 * n) / (0.035 * n)) ** 2)])
    bg = np.concatenate([0.3 + (t / n) ** 2, 1.1 - 0.6 * t / n])
    bg *= bg_scale / bg.sum()
    lo, hi = window
    hi = n if hi is None else hi
    vlo, vhi = vh_window if vh_window is not None else (lo, hi)
    setup = list(tttrlib.setup_vector("fit23", dt=dt, period=period, g_factor=1.37,
                                     l1=0.035, l2=0.018, convolution_stop=stop,
                                     soft_bifl_scatter_flag=False, objective="poisson_mle"))
    fit = tttrlib.DecayFit2("fit23", setup, irf.tolist())
    problem = tttrlib.DecayFitProblem(2, n, dt)
    problem.irf = tttrlib.VectorDouble(irf.tolist())
    problem.background = tttrlib.VectorDouble(bg.tolist())
    cfg = {"dt": dt, "period": period, "n": n, "setup": setup,
           "irf": irf.tolist(), "background": bg.tolist(),
           "fit_start": 0, "fit_stop": n, "sb": lo, "eb": hi,
           "vh_sb": vlo, "vh_eb": vhi, "convolution_mode": "fit23",
           "du": du, "coarsen": 1}
    if stop >= 0:
        cfg["convolution_stop"] = stop
    return tttrlib.PhotonMLE(json.dumps(cfg)), fit, problem, (lo, hi, vlo, vhi)


@pytest.mark.parametrize("n,dt,period", [(160, 0.08, 12.8), (512, 0.002, 12.5)])
@pytest.mark.parametrize("bg_scale", [0.3, 1.0, 2.5])
@pytest.mark.parametrize("params", [[3.4, 0.0, 0.37, 1.3], [3.4, 0.21, 0.37, 1.3],
                                   [0.65, 0.45, 0.23, 0.21]])
def test_exact_per_photon_emissions_equal_fit23_curve(n, dt, period, bg_scale, params):
    pm, fit, problem, _ = _model(n, dt, period, bg_scale)
    curve = np.asarray(fit.model_curve(params, problem)).reshape(2, n)
    # Query all bins of both channels, including duplicates and non-monotonic times.
    rng = np.random.default_rng(211)
    micro = np.concatenate([np.arange(n), np.arange(n), rng.integers(0, n, 77)]).astype(np.int32)
    pol = np.concatenate([np.zeros(n), np.ones(n), rng.integers(0, 2, 77)]).astype(np.int8)
    expected = np.log(curve[pol, micro])
    actual = np.asarray(pm.photon_log_prob(params, micro, pol, True))
    np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=2e-10)
    assert pm.log_likelihood(params, micro, pol, True) == pytest.approx(expected.sum(), rel=2e-11)


def test_windows_filter_photons_without_renormalizing_full_fit23_model():
    n = 200
    pm, fit, problem, (lo, hi, vlo, vhi) = _model(n, 0.08, 16.0, 1.7,
                                                    window=(45, 175), vh_window=(60, 190))
    params = [2.7, 0.3, 0.38, 1.4]
    curve = np.asarray(fit.model_curve(params, problem)).reshape(2, n)
    micro = np.tile(np.arange(n, dtype=np.int32), 2)
    pol = np.repeat(np.arange(2, dtype=np.int8), n)
    valid = ((pol == 0) & (micro >= lo) & (micro < hi)) | ((pol == 1) & (micro >= vlo) & (micro < vhi))
    logp = np.asarray(pm.photon_log_prob(params, micro, pol, True))
    assert np.all(np.isnan(logp[~valid]))
    np.testing.assert_allclose(logp[valid], np.log(curve[pol[valid], micro[valid]]), rtol=2e-10, atol=2e-10)
    assert pm.log_likelihood(params, micro, pol, True) == pytest.approx(logp[valid].sum(), rel=2e-11)


def test_two_states_have_composable_emissions_and_table_matches_dense_model():
    n = 160
    pm, fit, problem, _ = _model(n, 0.08, 12.8, 2.0, stop=90)
    micro = np.array([15, 30, 33, 33, 53, 95, 120, 157], np.int32)
    pol = np.array([0, 1, 0, 1, 0, 1, 1, 0], np.int8)
    states = [[1.2, 0.11, 0.34, 0.7], [4.1, 0.28, 0.38, 2.2]]
    expected = np.column_stack([np.log(np.asarray(fit.model_curve(p, problem)).reshape(2, n)[pol, micro])
                                for p in states])
    exact = np.column_stack([np.asarray(pm.photon_log_prob(p, micro, pol, True)) for p in states])
    table = np.column_stack([np.asarray(pm.photon_log_prob(p, micro, pol, False)) for p in states])
    np.testing.assert_allclose(exact, expected, rtol=2e-10, atol=2e-10)
    np.testing.assert_allclose(table, expected, rtol=2e-5, atol=2e-5)
    # One emission per photon and state, so a kinetic likelihood may select them independently.
    path = np.arange(micro.size) % 2
    assert exact[np.arange(micro.size), path].sum() == pytest.approx(
        expected[np.arange(micro.size), path].sum(), rel=2e-11)


def test_global_fit_with_fixed_rotation_is_stationary_for_exact_model():
    n, dt = 160, 0.08
    _, fit, problem, _ = _model(n, dt, n * dt)
    cfg = dict(convolution_mode="fit23", dt=dt, period=n * dt,
               irf=list(problem.irf), background=list(problem.background),
               g=1.37, l1=0.035, l2=0.018, x0=[3.0, 0.1, 0.38, 1.3],
               rho_mode="fixed", n_threads=1)
    pm = tttrlib.PhotonMLE(json.dumps(cfg))
    curve = np.asarray(fit.model_curve([3.4, 0.21, 0.38, 1.3], problem))
    sample = np.random.default_rng(914).choice(2 * n, 1000, p=curve / curve.sum())
    micro, pol = (sample % n).astype(np.int32), (sample // n).astype(np.int8)
    result = pm.fit_photons(micro, pol, np.array([0, len(micro)], np.int64)).columns()
    best = [result["tau"][0], result["gamma"][0], result["r0"][0], result["rho"][0], 0.0]
    ll = pm.log_likelihood(best, micro, pol, True)
    observed = np.bincount(sample, minlength=2 * n)
    predicted = np.asarray(fit.model_curve(best[:4], problem)) * observed.sum()
    occupied = observed > 0
    two_istar = -np.sum(observed[occupied] * np.log(predicted[occupied] / observed[occupied])) / n
    assert result["two_istar"][0] == pytest.approx(two_istar, rel=2e-10, abs=2e-10)
    for i, h in ((0, 1e-4), (1, 1e-5)):
        for sign in (-1, 1):
            candidate = list(best)
            candidate[i] += sign * h
            assert pm.log_likelihood(candidate, micro, pol, True) <= ll + 1e-7


def test_repeated_native_microtimes_match_weighted_sparse_input():
    n = 160
    pm, fit, problem, _ = _model(n, 0.08, 12.8)
    curve = np.asarray(fit.model_curve([3.4, 0.2, 0.37, 1.3], problem))
    sample = np.random.default_rng(315).choice(2 * n, 300, p=curve / curve.sum())
    micro, pol = (sample % n).astype(np.int32), (sample // n).astype(np.int8)
    bins, counts = np.unique(sample, return_counts=True)
    photons = pm.fit_photons(micro, pol, np.array([0, len(micro)], np.int64)).columns()
    sparse = pm.fit_csr(np.array([0, len(bins)], np.int64), bins.astype(np.int32),
                        counts.astype(np.int32), n).columns()
    for name in ("tau", "rho", "gamma", "log_likelihood", "two_istar"):
        np.testing.assert_allclose(photons[name], sparse[name], rtol=1e-9, atol=1e-9)
