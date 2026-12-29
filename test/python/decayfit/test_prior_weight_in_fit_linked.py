"""A prior weighs in `fit_linked` what it weighs in `lnprob`.

`lnprob` is the logarithm of the probability of the counts plus the logarithm of the
priors. `fit_linked` returns its maximum.
"""
import json

import numpy as np
import pytest
import tttrlib

N, DT = 128, 0.1
TRUE = [2.0, 0.0, 0.0, 1.0]


def fit_and_problem(photons=400, seed=11, n_channels=2):
    t = np.arange(N) * DT
    irf = np.tile(np.exp(-0.5 * ((t - 1.0) / 0.15) ** 2), 2)
    setup = tttrlib.setup_vector("fit23", dt=DT, period=N * DT, g_factor=1.0, l1=0.0, l2=0.0,
                                 convolution_stop=N - 1, soft_bifl_scatter_flag=False)
    fit = tttrlib.DecayFit2("fit23", setup, irf.tolist())
    problem = tttrlib.DecayFitProblem(2, N, DT)
    problem.irf = tttrlib.VectorDouble(irf.tolist())
    problem.background = tttrlib.VectorDouble((np.ones(2 * N) / (2 * N)).tolist())
    curve = np.asarray(fit.model_curve(TRUE, problem))
    counts = np.random.default_rng(seed).multinomial(photons, curve / curve.sum()).astype(float)
    problem.data = tttrlib.VectorDouble(counts.tolist())
    return fit, problem, counts


def lifetime_free(prior):
    constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, -1, -1, -1]))
    if prior is not None:
        constraints.set_prior_json(0, json.dumps(prior))
    return constraints


def best_lifetime(fit, problem, constraints, low=0.8, high=3.0):
    """The lifetime with the largest `lnprob`, on a grid of 0.5 ps."""
    grid = np.arange(low, high, 0.0005)
    values = [fit.lnprob([tau] + TRUE[1:], constraints, problem) for tau in grid]
    return float(grid[int(np.argmax(values))])


NORMAL = {"kind": "normal", "mu": 1.5, "sigma": 0.05}


def test_fit_linked_returns_the_maximum_of_lnprob():
    fit, problem, counts = fit_and_problem()
    constraints = lifetime_free(NORMAL)
    expected = best_lifetime(fit, problem, constraints)
    out = fit.fit_linked(problem, counts.tolist(), 1, 2 * N, [1.0] + TRUE[1:], constraints)
    assert out.parameters[0] == pytest.approx(expected, abs=0.003)
