"""fit26: a held fraction stays, and the scale of the two patterns does not matter.

The model is x1 times the first pattern plus (1 - x1) times the second, each pattern
divided by its sum. `fit`, `evaluate`, `lnprob` and `model_curve` use this one curve.
"""
import numpy as np
import pytest
import tttrlib

N, DT, PERIOD = 128, 0.1, 12.8


def patterns():
    t = np.arange(N) * DT
    slow = np.tile(np.exp(-t / 4.0), 2)
    fast = np.tile(np.exp(-t / 0.8), 2)
    return slow / slow.sum(), fast / fast.sum()


def fit_and_problem(scale_1=1.0, scale_2=1.0, share=0.3, photons=2000):
    slow, fast = patterns()
    counts = np.random.default_rng(5).multinomial(photons, share * slow + (1.0 - share) * fast)
    problem = tttrlib.DecayFitProblem(2, N, DT)
    problem.irf = tttrlib.VectorDouble((scale_1 * slow).tolist())
    problem.background = tttrlib.VectorDouble((scale_2 * fast).tolist())
    problem.data = tttrlib.VectorDouble(counts.astype(float).tolist())
    setup = tttrlib.setup_vector("fit26", dt=DT, period=PERIOD, soft_bifl_scatter_flag=False)
    return tttrlib.DecayFit2("fit26", setup, list(problem.irf)), problem


def constraints(code):
    return tttrlib.DecayFitConstraints(tttrlib.VectorInt32([code]))


def test_a_held_fraction_comes_back_as_given():
    fit, problem = fit_and_problem()
    out = fit.fit([0.9], constraints(-1), problem)
    assert out.parameters[0] == 0.9
    free = fit.fit([0.9], constraints(0), problem)
    assert free.parameters[0] == pytest.approx(0.3, abs=0.05)
    assert out.objective > free.objective


def test_the_reported_value_is_that_of_the_held_fraction():
    fit, problem = fit_and_problem()
    free = fit.fit([0.5], constraints(0), problem)
    again = fit.fit([free.parameters[0]], constraints(-1), problem)
    assert again.objective == pytest.approx(free.objective, rel=1e-9)


@pytest.mark.parametrize("scale_1, scale_2", [(3.0, 0.25), (1e3, 1e3), (1.0, 7.0)])
def test_the_scale_of_the_patterns_does_not_matter(scale_1, scale_2):
    plain_fit, plain = fit_and_problem()
    scaled_fit, scaled = fit_and_problem(scale_1, scale_2)
    held = constraints(-1)
    for x in ([0.3], [0.9]):
        assert scaled_fit.evaluate(x, scaled) == pytest.approx(plain_fit.evaluate(x, plain), rel=1e-9)
        assert scaled_fit.lnprob(x, held, scaled) == pytest.approx(plain_fit.lnprob(x, held, plain), rel=1e-9)
        np.testing.assert_allclose(scaled_fit.model_curve(x, scaled), plain_fit.model_curve(x, plain), rtol=1e-9)
    a, b = scaled_fit.fit([0.5], constraints(0), scaled), plain_fit.fit([0.5], constraints(0), plain)
    assert a.parameters[0] == pytest.approx(b.parameters[0], abs=1e-6)
    assert a.objective == pytest.approx(b.objective, rel=1e-6)


def test_the_curve_of_the_fit_is_the_curve_of_model_curve():
    fit, problem = fit_and_problem(3.0, 0.25)
    out = fit.fit([0.5], constraints(0), problem)
    model = np.asarray(problem.model)
    curve = np.asarray(fit.model_curve(list(out.parameters)[:1], problem))
    assert curve.sum() == pytest.approx(1.0, rel=1e-12)
    np.testing.assert_allclose(model / model.sum(), curve, rtol=1e-9)
    slow, fast = patterns()
    x = out.parameters[0]
    np.testing.assert_allclose(curve, x * slow + (1.0 - x) * fast, rtol=1e-9)
