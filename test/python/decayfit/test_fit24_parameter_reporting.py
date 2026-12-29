"""Fit24 reports the effective mixture used for its fitted curve and score.

The recorded BH SPC132 counts use estimated IRF/background and provider-derived
timing. They reproduce a reporting defect, not an instrument calibration or a
claim that a two-lifetime model is appropriate for this measurement.
"""

from pathlib import Path

import numpy as np
import pytest
import tttrlib
from two_istar import two_istar_p2s


@pytest.fixture
def measured_problem():
    """Construct a public provider problem without a ChiSurf dependency."""
    path = Path(__file__).resolve().parents[2] / "data/fit24_parameter_reporting.npz"
    with np.load(path, allow_pickle=False) as recorded:
        arrays = {key: recorded[key].copy() for key in recorded.files}
    dt = float(arrays["dt"])
    n_bins = arrays["data"].size // 2
    setup = tttrlib.setup_vector(
        "fit24",
        dt=dt,
        period=float(arrays["period"]),
        g_factor=float(arrays["g_factor"]),
        l1=float(arrays["l1"]),
        l2=float(arrays["l2"]),
        soft_bifl_scatter_flag=bool(arrays["BIFL_scatter"]),
        objective="p2s_mle" if bool(arrays["p2s_twoIstar"]) else "poisson_mle",
    )
    fit = tttrlib.DecayFit2("fit24", setup, arrays["irf"].tolist())
    problem = tttrlib.DecayFitProblem(2, n_bins, dt)
    problem.irf = tttrlib.VectorDouble(arrays["irf"].tolist())
    problem.background = tttrlib.VectorDouble(arrays["bg"].tolist())
    problem.data = tttrlib.VectorDouble(arrays["data"].astype(float).tolist())
    return fit, problem, arrays


def _assert_report_reconstructs_fit(fit, problem, result):
    """Compare public forward prediction and evaluation with the realized fit."""
    realized = np.asarray(problem.model).copy().reshape(2, -1)
    reported = list(result.parameters)
    predicted = np.asarray(fit.model_curve(reported, problem)).reshape(2, -1)
    np.testing.assert_allclose(
        predicted / predicted.sum(axis=1, keepdims=True),
        realized / realized.sum(axis=1, keepdims=True),
        rtol=1e-12,
        atol=1e-14,
    )
    # evaluate returns the minimizer's likelihood; fit reports the deviance.
    # Refit fixed reported parameters to compare the same reported statistic.
    refitted = fit.fit(
        reported,
        tttrlib.DecayFitConstraints(tttrlib.VectorInt32([-1] * 5)),
        problem,
    )
    assert refitted.objective == pytest.approx(result.objective, rel=1e-12)


@pytest.mark.parametrize(
    "slot, raw, effective",
    [
        (3, -0.1, 0.0),
        (3, 1.2, 0.999),
        (3, 0.4, 0.4),
        (1, -0.1, 0.0),
        (1, 1.2, 0.999),
        (4, -0.1, 0.0),
    ],
)
def test_fixed_projected_parameters_report_the_realized_curve(
    measured_problem,
    slot,
    raw,
    effective,
):
    """Existing input correction applies even when the caller fixes a slot."""
    fit, problem, arrays = measured_problem
    initial = arrays["x0"].copy()
    initial[slot] = raw
    constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([-1] * 5))
    result = fit.fit(initial.tolist(), constraints, problem)
    expected = initial.copy()
    expected[slot] = effective
    np.testing.assert_allclose(list(result.parameters), expected, rtol=0, atol=1e-14)
    _assert_report_reconstructs_fit(fit, problem, result)


def test_measured_fit_reports_the_mixture_used_for_its_unchanged_score(measured_problem):
    """A legal starting mixture can reach the projection boundary in real data."""
    fit, problem, arrays = measured_problem
    links = np.where(arrays["fixed"], -1, 0).astype(int).tolist()
    result = fit.fit(
        arrays["x0"].tolist(),
        tttrlib.DecayFitConstraints(tttrlib.VectorInt32(links)),
        problem,
    )
    assert 0.0 <= result.parameters[3] <= 1.0
    # The data have channels with photons in one detector only: the reported 2I* was
    # 1.7065 while the reference of these channels had 2 Z_i / W too little.
    one_sided = (arrays["data"].reshape(2, -1) > 0).sum(axis=0) == 1
    assert one_sided.any()
    independent = two_istar_p2s(arrays["data"], np.asarray(problem.model))
    assert result.objective == pytest.approx(independent, rel=1e-9)
    assert result.objective == pytest.approx(1.972106601390351, rel=1e-9)
    expected = arrays["result_x"].copy()
    expected[3] = 0.0
    np.testing.assert_allclose(list(result.parameters), expected, rtol=1e-6, atol=1e-7)
    np.testing.assert_allclose(
        np.asarray(problem.model), arrays["result_curve"], rtol=1e-6, atol=1e-7
    )
    _assert_report_reconstructs_fit(fit, problem, result)


@pytest.mark.parametrize("one_channel", [False, True])
def test_a_fit_without_a_background_pattern(one_channel):
    """The share of the background was divided by the sum of its pattern: 0/0, no result."""
    n, dt = 512, 0.032
    t = np.arange(n) * dt
    irf = np.exp(-0.5 * ((t - 1.3) / 0.1) ** 2)
    law = 0.6 * np.exp(-t / 1.0) + 0.4 * np.exp(-t / 4.0)
    law[0] /= 2                                         # trapezoid rule, as in the fit
    light = np.convolve(irf, law)[:n]
    channels = 1 if one_channel else 2
    counts = np.round(np.tile(light, channels) * 1e7 / light.sum())
    problem = tttrlib.DecayFitProblem(channels, n, dt)
    problem.irf = tttrlib.VectorDouble(np.tile(irf / irf.sum(), channels).tolist())
    problem.background = tttrlib.VectorDouble([0.0] * counts.size)
    problem.data = tttrlib.VectorDouble(counts.tolist())
    fit = tttrlib.DecayFit2("fit24", tttrlib.setup_vector("fit24", dt=dt, period=1e3), list(problem.irf))
    held = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, -1, 0, 0, -1]))
    result = fit.fit([0.7, 0.0, 3.0, 0.5, 0.0], held, problem)
    assert list(result.parameters)[0] == pytest.approx(1.0, rel=0.02)
    assert list(result.parameters)[2] == pytest.approx(4.0, rel=0.02)
    assert np.isfinite(result.objective)


def test_a_model_that_equals_the_counts_has_the_two_istar_zero():
    """2I* compares with the best possible model, so it is 0 there and never below.

    The model of fit26 is a mixture of two patterns; with the counts as the pattern it is
    the data. A third of the channels have photons in one detector only.
    """
    counts = np.array([5, 0, 3, 2, 0, 9, 4, 1, 0, 2, 7, 0], dtype=float)
    n = counts.size // 2
    problem = tttrlib.DecayFitProblem(2, n, 1.0)
    problem.irf = tttrlib.VectorDouble(counts.tolist())
    problem.background = tttrlib.VectorDouble(np.ones(2 * n).tolist())
    problem.data = tttrlib.VectorDouble(counts.tolist())
    setup = tttrlib.setup_vector("fit26", dt=1.0, period=float(n), objective="p2s_mle")
    fit = tttrlib.DecayFit2("fit26", setup, counts.tolist())
    held = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([-1]))
    exact = fit.fit([1.0], held, problem)
    np.testing.assert_allclose(np.asarray(problem.model), counts, atol=1e-9)
    assert exact.objective == pytest.approx(0.0, abs=1e-9)
    assert fit.fit([0.7], held, problem).objective > 0.01
