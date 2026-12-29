"""fit23: `converged` is False when the search of the lifetime alone ends at a limit.

With only the lifetime free the search runs between 0.001 ns and the excitation period.
A lifetime at one of these limits is the limit, not a minimum.
"""
import numpy as np
import pytest
import tttrlib

N, DT = 64, 0.032
PERIOD = N * DT                                   # 2.048 ns
ONLY_TAU = [0, -1, -1, -1]


def fit_and_problem(tau, irf_kind):
    irf = np.zeros(2 * N)
    if irf_kind == "one channel":
        irf[4] = irf[N + 4] = 1.0
    else:
        t = np.arange(N) * DT
        irf = np.tile(np.exp(-0.5 * ((t - 0.2) / 0.05) ** 2), 2)
    setup = tttrlib.setup_vector("fit23", dt=DT, period=PERIOD, soft_bifl_scatter_flag=False)
    fit = tttrlib.DecayFit2("fit23", setup, irf.tolist())
    problem = tttrlib.DecayFitProblem(2, N, DT)
    problem.irf = tttrlib.VectorDouble(irf.tolist())
    problem.background = tttrlib.VectorDouble([0.0] * (2 * N))
    problem.data = tttrlib.VectorDouble([1.0] * (2 * N))
    fit.evaluate([tau, 0.0, 0.0, 1.0], problem)
    model = np.asarray(problem.model)
    problem.data = tttrlib.VectorDouble(np.round(model / model.sum() * 1.0e6).tolist())
    return fit, problem


def converged(fit, problem):
    out = fit.fit([0.6, 0.0, 0.0, 1.0], tttrlib.DecayFitConstraints(tttrlib.VectorInt32(ONLY_TAU)), problem)
    return out.parameters[0], tttrlib.results_as_dict("fit23", list(out.results))["converged"]


@pytest.mark.parametrize("irf_kind", ["one channel", "wide"])
def test_a_lifetime_longer_than_the_period_is_not_converged(irf_kind):
    tau, flag = converged(*fit_and_problem(5.0, irf_kind))
    assert tau == pytest.approx(PERIOD, abs=0.01)
    assert flag is False


@pytest.mark.parametrize("irf_kind", ["one channel", "wide"])
def test_a_lifetime_within_the_limits_is_converged(irf_kind):
    tau, flag = converged(*fit_and_problem(0.8, irf_kind))
    assert tau == pytest.approx(0.8, abs=0.02)
    assert flag is True


def test_the_registry_says_so():
    import json
    entry = json.loads(tttrlib.registry_json())["fit"]["fit23"]
    text = entry["results_schema"]["properties"]["converged"]["description"]
    assert "limit of the lifetime" in text
