# SPDX-License-Identifier: MIT
"""Standalone sparse photon fits compared to fit23's dense solver on identical data."""
import json

import numpy as np
import pytest

tttrlib = pytest.importorskip("tttrlib")
if not hasattr(tttrlib, "PhotonMLE"):
    pytest.skip("tttrlib built without PhotonMLE", allow_module_level=True)


def _fixture(objective, soft_bifl, fixed_gamma, window, shift, bg_scale=1.0):
    n, dt = 128, 0.08
    t = np.arange(n, dtype=float)
    irf = np.concatenate([np.exp(-0.5 * ((t - 24) / 2.5) ** 2),
                          0.7 * np.exp(-0.5 * ((t - 26) / 3.0) ** 2)])
    bg = np.concatenate([0.4 + t / n, 1.5 - 0.8 * t / n])
    bg *= bg_scale / bg.sum()
    setup = list(tttrlib.setup_vector("fit23", dt=dt, period=n * dt, g_factor=1.37,
                                     l1=0.035, l2=0.018,
                                     soft_bifl_scatter_flag=soft_bifl, objective=objective))
    fit = tttrlib.DecayFit2("fit23", setup, irf.tolist())
    problem = tttrlib.DecayFitProblem(2, n, dt)
    problem.irf = tttrlib.VectorDouble(irf.tolist())
    problem.background = tttrlib.VectorDouble(bg.tolist())
    x0 = [3.0, 0.12, 0.38, 1.2]
    link = [0, -1 if fixed_gamma else 0, -1, 0]
    constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32(link))
    cfg = {"fit_mode": "fit23", "convolution_mode": "fit23", "setup": setup,
           "dt": dt, "period": n * dt, "n": n, "irf": irf.tolist(),
           "background": bg.tolist(), "x0": x0, "link": link,
           "rho_mode": "perrin", "coarsen": 1, "n_threads": 1,
           "sb": window[0], "eb": window[1], "vh_sb": window[0], "vh_eb": window[1],
           "fit_start": window[0], "fit_stop": n, "shift": shift}
    rng = np.random.default_rng(2026)
    micros, pols, offsets, dense = [], [], [0], []
    for count, tau, gamma in ((80, 1.7, 0.05), (250, 3.4, 0.18), (600, 4.5, 0.32)):
        curve = np.asarray(fit.model_curve([tau, gamma, 0.38, 1.2], problem))
        sample = rng.choice(2 * n, count, p=curve / curve.sum())
        p = (sample // n).astype(np.int8)
        m = (sample % n).astype(np.int32)
        # Input VH photons are unshifted; the data passed to fit23 are rolled first.
        m[p == 1] = (m[p == 1] - shift) % n
        micros.append(m)
        pols.append(p)
        offsets.append(offsets[-1] + count)
        rows = np.zeros((2, n), dtype=float)
        for pol, mt in zip(p, m):
            dest = (int(mt) + shift) % n if pol == 1 else int(mt)
            if window[0] <= dest < window[1]:
                rows[pol, dest] += 1
        dense.append(rows.ravel())
    return (tttrlib.PhotonMLE(json.dumps(cfg)), fit, problem, constraints, x0,
            np.concatenate(micros), np.concatenate(pols), np.array(offsets, np.int64), np.array(dense))


@pytest.mark.parametrize("objective,soft_bifl", [("p2s_mle", False), ("p2s_mle", True),
                                                  ("poisson_mle", False), ("poisson_mle", True)])
@pytest.mark.parametrize("fixed_gamma", [False, True])
@pytest.mark.parametrize("window,shift", [((0, 128), 0), ((20, 112), 3), ((30, 120), -2)])
@pytest.mark.parametrize("source", ["photons", "csr"])
def test_sparse_photon_fit_matches_fit23(objective, soft_bifl, fixed_gamma, window, shift, source):
    pm, fit, problem, constraints, x0, micro, pol, offsets, dense = _fixture(
        objective, soft_bifl, fixed_gamma, window, shift)
    expected = []
    for row in dense:
        problem.data = tttrlib.VectorDouble(row.tolist())
        out = fit.fit(x0, constraints, problem)
        expected.append([*out.parameters, out.objective])
    expected = np.asarray(expected)
    if source == "photons":
        out = pm.fit_photons(micro, pol, offsets).columns()
    else:
        bins, counts, indptr = [], [], [0]
        n = dense.shape[1] // 2
        # CSR inputs are the unshifted raw detector bins, exactly as in BurstPipeline.
        for i in range(len(offsets) - 1):
            sl = slice(offsets[i], offsets[i + 1])
            col = pol[sl].astype(np.int32) * n + micro[sl]
            b, c = np.unique(col, return_counts=True)
            bins.extend(b)
            counts.extend(c)
            indptr.append(len(bins))
        out = pm.fit_csr(np.array(indptr, np.int64), np.array(bins, np.int32),
                         np.array(counts, np.int32), n).columns()
    actual = np.column_stack([out[k] for k in ("tau", "gamma", "r0", "rho", "two_istar")])
    # The two objectives differ by rounding (see the next test), so the search may stop at
    # another place of a flat valley: 196 photons do not tell a lifetime and a rotation time
    # that are both 5 % longer. A fit as good as the other, to 0.1 in 2I* of all channels,
    # is the same result; anywhere else the parameters agree to 1 %.
    n = dense.shape[1] // 2
    for i, row in enumerate(dense):
        problem.data = tttrlib.VectorDouble(row.tolist())
        found, reference = (fit.evaluate(list(p[i, :4]), problem) for p in (actual, expected))
        if n * abs(found - reference) < 0.1:
            np.testing.assert_allclose(actual[i, :4], expected[i, :4], rtol=0.1, atol=1e-6)
            actual[i, :4] = expected[i, :4]
    np.testing.assert_allclose(actual, expected, rtol=0.01, atol=1e-6,
                               err_msg=f"{objective}, soft={soft_bifl}, fixed_gamma={fixed_gamma}, "
                                       f"window={window}, shift={shift}, source={source}")


@pytest.mark.parametrize("objective,soft_bifl", [("p2s_mle", False), ("p2s_mle", True),
                                                  ("poisson_mle", False), ("poisson_mle", True)])
@pytest.mark.parametrize("window,shift", [((0, 128), 0), ((20, 112), 3), ((30, 120), -2)])
@pytest.mark.parametrize("bg_scale", [0.4, 1.0, 2.0])
def test_fixed_parameter_sparse_objective_matches_fit23(objective, soft_bifl, window, shift, bg_scale):
    pm, fit, problem, _, _, micro, pol, offsets, dense = _fixture(
        objective, soft_bifl, False, window, shift, bg_scale)
    for i, row in enumerate(dense):
        problem.data = tttrlib.VectorDouble(row.tolist())
        sl = slice(offsets[i], offsets[i + 1])
        for params in ([3.0, 0.12, 0.38, 1.2], [1.8, 0.37, 0.25, 0.5]):
            expected = fit.evaluate(params, problem)
            actual = pm.fit23_objective(params, micro[sl], pol[sl])
            assert actual == pytest.approx(expected, rel=1e-10, abs=1e-10)
