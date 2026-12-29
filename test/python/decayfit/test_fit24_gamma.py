"""fit24: the background fraction gamma.

gamma has its own limits, 0 and 0.999, whatever the fraction A2 of the second lifetime
is. A held gamma comes back as given. gamma is also what the anisotropy without the
background (`r_scatter`) is computed from.
"""
import numpy as np
import pytest
import tttrlib

N, DT = 128, 0.1
TRUE = [1.0, 0.3, 4.0, 0.8, 0.0]


def fit_and_problem(soft_bifl=False, photons=5000):
    t = np.arange(N) * DT
    irf = np.tile(np.exp(-0.5 * ((t - 1.0) / 0.15) ** 2), 2)
    setup = tttrlib.setup_vector("fit24", dt=DT, period=N * DT, g_factor=1.0, l1=0.0, l2=0.0,
                                 convolution_stop=N - 1, soft_bifl_scatter_flag=soft_bifl)
    fit = tttrlib.DecayFit2("fit24", setup, irf.tolist())
    problem = tttrlib.DecayFitProblem(2, N, DT)
    problem.irf = tttrlib.VectorDouble(irf.tolist())
    # all background light in the detector VV: the background changes the anisotropy
    background = np.concatenate([np.ones(N), np.zeros(N)]) / N
    problem.background = tttrlib.VectorDouble(background.tolist())
    curve = np.asarray(fit.model_curve(TRUE, problem))
    counts = np.random.default_rng(3).multinomial(photons, curve / curve.sum()).astype(float)
    problem.data = tttrlib.VectorDouble(counts.tolist())
    return fit, problem, counts


def codes(*values):
    return tttrlib.DecayFitConstraints(tttrlib.VectorInt32(list(values)))


def test_a_held_gamma_comes_back_as_given():
    """gamma + A2 = 1.1 here: gamma was set to 0.999."""
    fit, problem, _ = fit_and_problem()
    out = fit.fit(TRUE, codes(-1, -1, -1, -1, -1), problem)
    assert list(out.parameters)[:5] == TRUE
    out = fit.fit([0.8, 0.3, 3.0, 0.8, 0.0], codes(0, -1, 0, -1, -1), problem)
    assert out.parameters[1] == 0.3
    assert out.parameters[3] == 0.8


def test_a_free_gamma_is_found_beside_a_large_a2():
    fit, problem, _ = fit_and_problem(photons=200000)
    out = fit.fit([1.0, 0.2, 4.0, 0.8, 0.0], codes(-1, 0, -1, -1, -1), problem)
    assert out.parameters[1] == pytest.approx(0.3, abs=0.02)


def test_the_curve_of_evaluate_is_that_of_the_given_gamma():
    fit, problem, _ = fit_and_problem()
    fit.evaluate(TRUE, problem)
    # the expected photons are scaled in each detector on its own
    model = np.asarray(problem.model).reshape(2, N)
    curve = np.asarray(fit.model_curve(TRUE, problem)).reshape(2, N)
    for detector in range(2):
        np.testing.assert_allclose(model[detector] / model[detector].sum(),
                                   curve[detector] / curve[detector].sum(), rtol=1e-9)


def test_r_scatter_is_the_anisotropy_without_the_background():
    fit, problem, counts = fit_and_problem()
    out = fit.fit(TRUE, codes(-1, -1, -1, -1, -1), problem)
    named = tttrlib.results_as_dict("fit24", list(out.results))
    vv, vh = counts.reshape(2, -1).sum(axis=1)
    assert named["r_experimental"] == pytest.approx((vv - vh) / (vv + 2.0 * vh), rel=1e-9)
    gamma, total = TRUE[1], vv + vh
    f_vv, f_vh = vv - gamma * total, vh              # the background lies in VV only
    assert named["r_scatter"] == pytest.approx((f_vv - f_vh) / (f_vv + 2.0 * f_vh), rel=1e-9)
    assert named["r_scatter"] < named["r_experimental"] - 0.05


def test_fit24_refuses_the_soft_bifl_flag():
    """gamma is searched in fit24, and the term that fit25 adds for the flag has no optimum in gamma."""
    with pytest.raises(Exception, match="soft_bifl_scatter_flag"):
        fit_and_problem(soft_bifl=True)
    defaults = tttrlib.setup_vector("fit24", dt=DT, period=N * DT)
    flag = list(tttrlib.decay_fit_setup_names("fit24")).index("soft_bifl_scatter_flag")
    assert defaults[flag] == 0.0                                        # off unless asked for
    assert tttrlib.setup_vector("fit23", dt=DT, period=N * DT)[flag] == 1.0
    fit, problem, _ = fit_and_problem(soft_bifl=False)
    by_default = tttrlib.DecayFit2("fit24", tttrlib.setup_vector(
        "fit24", dt=DT, period=N * DT, g_factor=1.0, l1=0.0, l2=0.0, convolution_stop=N - 1), list(problem.irf))
    assert by_default.evaluate(TRUE, problem) == fit.evaluate(TRUE, problem)
