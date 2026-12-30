"""Occupied-bin scoring must reproduce fit23's dense solver results.

Both paths add the same terms in the same order; the dense one also adds the zeros of the empty
bins. They are bit-identical unless the compiler fuses multiply and add, which it may do in one
loop and not in the other (GCC for x86-64-v3): then the objective differs in its last digits and
the minimum found from it accordingly.
"""
import numpy as np
import pytest

import tttrlib


@pytest.mark.parametrize("objective", ["poisson_mle", "p2s_mle"])
@pytest.mark.parametrize("soft", [False, True])
@pytest.mark.parametrize("fixed_bg", [False, True])
def test_sparse_and_dense_fit23_match(monkeypatch, objective, soft, fixed_bg):
    n, dt = 256, 0.1
    t = np.arange(n) * dt
    irf = np.concatenate([np.exp(-((t - 1.5) / 0.2) ** 2),
                          0.8 * np.exp(-((t - 1.6) / 0.23) ** 2)])
    bg = np.concatenate([1 + t / t[-1], 0.5 + np.exp(-t)])
    bg /= bg.sum()
    p = tttrlib.DecayFitProblem(2, n, dt)
    p.irf = tttrlib.VectorDouble(irf.tolist())
    p.background = tttrlib.VectorDouble(bg.tolist())
    setup = list(tttrlib.setup_vector("fit23", dt=dt, period=n * dt, g_factor=1.3,
        l1=0.03, l2=0.02, soft_bifl_scatter_flag=soft, objective=objective))
    fit = tttrlib.DecayFit2("fit23", setup, irf.tolist())
    curve = np.asarray(fit.model_curve([3.5, 0.2, 0.38, 1.2], p))
    curve /= curve.sum()
    rng = np.random.default_rng(17)
    data = np.concatenate([rng.multinomial(count, curve) for count in (20, 70, 200)]).astype(float).tolist()
    constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, -1 if fixed_bg else 0, -1, 0]))

    def run(dense):
        monkeypatch.setenv("TTTRLIB_FIT23_DENSE", str(dense))
        out = fit.fit_many(p, data, 3, 2 * n, [3.0, 0.2, 0.38, 1.2], constraints)
        return [np.asarray(out.parameters), np.asarray(out.objective), np.asarray(out.results)]

    (parameters, objectives, results), actual = run(1), run(0)
    # The two sums round differently, so the optimiser may take other steps to the same optimum:
    # the objective agrees best, and the step count (third result of a fit) is not compared.
    np.testing.assert_allclose(actual[1], objectives, rtol=1e-9)
    # A background fraction of 1e-7 is none: its digits depend on the steps.
    np.testing.assert_allclose(actual[0], parameters, rtol=1e-6, atol=1e-7)
    results, sparse = results.reshape(3, 5), actual[2].reshape(3, 5)
    np.testing.assert_allclose(np.delete(sparse, 2, 1), np.delete(results, 2, 1), rtol=1e-6, atol=1e-9)
    assert (sparse[:, 2] > 0).all()
