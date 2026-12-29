"""A prior with a shape moves the result of `fit` and `fit_many` to the maximum of `lnprob`.

`lnprob` is the logarithm of the probability of the counts plus the logarithm of the
priors. A uniform prior is a pair of limits and nothing else, and a prior on a held
parameter has no effect.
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


def test_fit_returns_the_maximum_of_lnprob():
    fit, problem, _ = fit_and_problem()
    free = fit.fit([1.0] + TRUE[1:], lifetime_free(None), problem).parameters[0]
    constraints = lifetime_free(NORMAL)
    expected = best_lifetime(fit, problem, constraints)
    assert 1.5 < expected < free - 0.1, "the prior has to move the maximum for this test"
    out = fit.fit([1.0] + TRUE[1:], constraints, problem)
    assert out.parameters[0] == pytest.approx(expected, abs=0.003)
    # the reported 2I* is that of the returned parameters
    held = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([-1, -1, -1, -1]))
    assert out.objective == pytest.approx(fit.fit(list(out.parameters), held, problem).objective, rel=1e-9)


def test_fit_many_returns_the_maximum_of_lnprob_in_every_row():
    fit, problem, counts = fit_and_problem()
    constraints = lifetime_free(NORMAL)
    expected = best_lifetime(fit, problem, constraints)
    batch = fit.fit_many(problem, np.tile(counts, 3).tolist(), 3, 2 * N, [1.0] + TRUE[1:], constraints)
    for row in range(3):
        assert batch.parameters[row * 4] == pytest.approx(expected, abs=0.003)


def test_a_uniform_prior_changes_nothing_inside_its_limits():
    fit, problem, _ = fit_and_problem()
    free = fit.fit([1.0] + TRUE[1:], lifetime_free(None), problem)
    boxed = fit.fit([1.0] + TRUE[1:], lifetime_free({"kind": "uniform", "lb": 0.5, "ub": 6.0}), problem)
    assert boxed.parameters[0] == free.parameters[0]
    assert boxed.objective == free.objective


def test_a_prior_on_a_held_parameter_changes_nothing():
    fit, problem, _ = fit_and_problem()
    free = fit.fit([1.0] + TRUE[1:], lifetime_free(None), problem)
    constraints = lifetime_free(None)
    constraints.set_prior_json(3, json.dumps({"kind": "normal", "mu": 5.0, "sigma": 0.1}))
    held = fit.fit([1.0] + TRUE[1:], constraints, problem)
    assert held.parameters[0] == free.parameters[0]
