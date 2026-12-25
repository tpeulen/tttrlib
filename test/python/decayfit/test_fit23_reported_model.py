"""fit23 reports the model and objective of the parameters it returns.

The optimiser's last evaluation is a line-search trial, and with every parameter held there is
no evaluation at all: the reported objective was then that of the trial, or of the previous fit.
"""
import numpy as np
import pytest

import tttrlib

N, DT = 64, 0.25
START = [2.0, 0.02, 0.38, 1.2]


def _fit_and_problem(tau=3.0, photons=400):
    t = np.arange(N) * DT
    irf = np.tile(np.exp(-0.5 * ((t - 2.0) / 0.2) ** 2), 2)
    setup = tttrlib.setup_vector("fit23", dt=DT, period=N * DT, g_factor=1.0, l1=0.03, l2=0.04,
                                 convolution_stop=N - 1, soft_bifl_scatter_flag=False)
    fit = tttrlib.DecayFit2("fit23", setup, irf.tolist())
    problem = tttrlib.DecayFitProblem(2, N, DT)
    problem.irf = tttrlib.VectorDouble(irf.tolist())
    problem.background = tttrlib.VectorDouble((np.ones(2 * N) / (2 * N)).tolist())
    curve = np.asarray(fit.model_curve([tau, 0.05, 0.38, 1.2], problem))
    data = np.random.default_rng(3).multinomial(photons, curve / curve.sum())
    problem.data = tttrlib.VectorDouble(data.astype(float).tolist())
    return fit, problem


def _constraints(*fixed):
    return tttrlib.DecayFitConstraints(tttrlib.VectorInt32([-1 if f else 0 for f in fixed]))


def test_held_parameters_do_not_report_the_previous_fit():
    held = _constraints(1, 1, 1, 1)
    fit, problem = _fit_and_problem()
    fresh = fit.fit([0.9, 0.02, 0.38, 1.2], held, problem).objective
    fit, problem = _fit_and_problem()
    fit.fit(START, _constraints(0, 0, 1, 1), problem)
    assert fit.fit([0.9, 0.02, 0.38, 1.2], held, problem).objective == pytest.approx(fresh, rel=1e-12)


@pytest.mark.parametrize("fixed", [(0, 0, 1, 1), (0, 0, 0, 1), (0, 1, 1, 1)])
def test_the_objective_is_that_of_the_returned_parameters(fixed):
    fit, problem = _fit_and_problem()
    out = fit.fit(START, _constraints(*fixed), problem)
    again = fit.fit(list(out.parameters), _constraints(1, 1, 1, 1), problem)
    assert list(again.parameters) == pytest.approx(list(out.parameters), rel=1e-12)
    assert out.objective == pytest.approx(again.objective, rel=1e-9)
