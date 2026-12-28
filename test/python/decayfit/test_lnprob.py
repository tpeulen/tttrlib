"""`DecayFit2.lnprob`: ln of the probability of all counts, not per channel.

Values against the probabilities written out, widths against the scatter of repeated fits.
"""
import json
import math

import numpy as np
import pytest
import tttrlib

from test_fit_range import CASES, DT, N, PERIOD, R0, RHO, TAU, decay, response

PATTERNS = "fit26"
MODELS = {name: case[1] for name, case in CASES.items()}
MODELS[PATTERNS] = [0.3]


def curves(name):
    """The light per detection channel, each photon once."""
    if name == PATTERNS:
        slow, fast = patterns()
        light = (0.3 * slow + 0.7 * fast).reshape(2, N)
    else:
        light = np.array([decay(spectrum, response()) for spectrum in CASES[name][0]])
    return light / light.sum()


def patterns():
    slow, fast = (np.tile(decay([1.0, tau], response()), 2) for tau in (5.0, 1.0))
    return slow / slow.sum(), fast / fast.sum()


def problem_of(name, counts):
    problem = tttrlib.DecayFitProblem(counts.shape[0], counts.shape[1], DT)
    if name == PATTERNS:
        irf, background = patterns()
    else:
        irf = np.zeros(counts.shape)
        irf[:, :N] = response()
        background = [] if name.startswith("fit_nexp") else np.full(counts.shape, 1.0 / counts.size)
    problem.irf = tttrlib.VectorDouble(np.ravel(irf).tolist())
    problem.background = tttrlib.VectorDouble(np.ravel(background).tolist())
    problem.data = tttrlib.VectorDouble(counts.ravel().astype(float).tolist())
    return problem


def fit_of(name, problem, objective="poisson_mle", **setup):
    model = name.split(",")[0]
    if model == "fit_nexp":
        setup["n_exponentials"] = 1
    else:
        setup.setdefault("soft_bifl_scatter_flag", False)
        setup["objective"] = objective
    return tttrlib.DecayFit2(model, tttrlib.setup_vector(model, dt=DT, period=PERIOD, **setup), list(problem.irf))


def held(n, *free):
    return tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0 if i in free else -1 for i in range(n)]))


def ln_poisson(c, m):
    return c * math.log(m) - m - math.lgamma(c + 1.0) if c > 0 else -m


def ln_p2s(c, mp, ms):
    """ln P(P + 2 S = c) for Poisson P and S."""
    terms = [ln_poisson(c - 2 * s, mp) + ln_poisson(s, ms) for s in range(c // 2 + 1)]
    top = max(terms)
    return top + math.log(sum(math.exp(t - top) for t in terms))


@pytest.mark.parametrize("fit_range", [(0, -1), (44, 200)])
@pytest.mark.parametrize("name", MODELS)
class TestValue:

    def test_it_is_the_probability_of_the_counts(self, name, fit_range):
        counts = np.random.default_rng(1).poisson(3000 * curves(name))
        problem = problem_of(name, counts)
        x = MODELS[name]
        value = fit_of(name, problem, fit_start=fit_range[0], fit_stop=fit_range[1]).lnprob(
            x, held(len(x)), problem)
        inside = slice(fit_range[0], fit_range[1] if fit_range[1] > 0 else N)
        c, m = counts[:, inside], np.asarray(problem.model).reshape(counts.shape)[:, inside]
        if name == "fit25":                               # it scores P + 2 S
            expected = sum(ln_p2s(int(p + 2 * s), mp, ms) for p, s, mp, ms in zip(c[0], c[1], m[0], m[1]))
        else:
            expected = sum(map(ln_poisson, c.ravel(), m.ravel()))
        assert value == pytest.approx(expected, rel=1e-9)

    def test_a_long_axis_without_later_photons_changes_nothing(self, name, fit_range):
        if name == PATTERNS:
            pytest.skip("fit26 has no period")
        counts = np.random.default_rng(1).poisson(3000 * curves(name))
        tagged = np.hstack([counts, np.zeros((counts.shape[0], 150), int)])
        x, values = MODELS[name], []
        for data in (counts, tagged):
            problem = problem_of(name, data)
            values.append(fit_of(name, problem, fit_start=fit_range[0], fit_stop=fit_range[1]).lnprob(
                x, held(len(x)), problem))
        assert values[1] == pytest.approx(values[0], rel=1e-12)


@pytest.mark.parametrize("name", ["fit23", "fit24", "fit23, one channel"])
@pytest.mark.parametrize("objective", ["p2s_mle", "neyman_lsq", "gehrels_lsq"])
def test_the_other_objectives(name, objective):
    counts = np.random.default_rng(2).poisson(3000 * curves(name))
    problem = problem_of(name, counts)
    x = MODELS[name]
    value = fit_of(name, problem, objective).lnprob(x, held(len(x)), problem)
    c, m = counts.astype(float), np.asarray(problem.model).reshape(counts.shape)
    if objective == "neyman_lsq":
        expected = -0.5 * np.sum((c - m) ** 2 / np.maximum(c, 1.0))
    elif objective == "gehrels_lsq":
        expected = -0.5 * np.sum((c - m) ** 2 / (1.0 + np.sqrt(c + 0.75)) ** 2)
    elif len(c) == 1:                                     # nothing to add: the counts themselves
        expected = sum(map(ln_poisson, c.ravel(), m.ravel()))
    else:
        expected = sum(ln_p2s(int(p + 2 * s), mp, ms) for p, s, mp, ms in zip(c[0], c[1], m[0], m[1]))
    assert value == pytest.approx(expected, rel=1e-9)


WIDTHS = {
    # objective, free parameter, start, step for the curvature
    "fit23": ("poisson_mle", 0, [TAU, 0.0, R0, RHO], 0.05),
    "fit23, P+2S": ("p2s_mle", 0, [TAU, 0.0, R0, RHO], 0.05),
    "fit23, one channel": ("poisson_mle", 0, [TAU, 0.0, 0.0, 1.0], 0.05),
    "fit24": ("poisson_mle", 2, [1.0, 0.0, TAU, 0.4, 0.0], 0.05),
    "photonmle": ("poisson_mle", 0, [TAU, 0.0, R0, RHO], 0.05),
    "photonmle, one channel": ("poisson_mle", 0, [TAU, 0.0, 0.0, 1.0], 0.05),
    "fit_nexp": ("poisson_mle", 0, [TAU, 1.0], 0.05),
    PATTERNS: ("poisson_mle", 0, [0.3], 0.01),
}


@pytest.mark.parametrize("fit_range", [(0, -1), (44, 200)])
@pytest.mark.parametrize("name", WIDTHS)
def test_its_width_is_the_scatter_of_repeated_fits(name, fit_range):
    """600 decays of 4000 photons: the scatter is known to 3 %. The value divided by the
    channels gives 22 (two polarisations) or 16 times (one) the scatter."""
    objective, place, truth, step = WIDTHS[name]
    model = name.replace(", P+2S", "")
    light, rng = curves(model), np.random.default_rng(3)
    constraints = held(len(truth), place)
    problem = problem_of(model, rng.poisson(4000 * light))
    fit = fit_of(model, problem, objective, fit_start=fit_range[0], fit_stop=fit_range[1])
    found, widths = [], []
    for _ in range(600):
        problem.data = tttrlib.VectorDouble(rng.poisson(4000 * light).ravel().astype(float).tolist())
        x = np.array(fit.fit(truth, constraints, problem).parameters)
        found.append(x[place])
        values = []
        for k in (-1, 0, 1):
            at = x.copy()
            at[place] += k * step
            values.append(fit.lnprob(at.tolist(), constraints, problem))
        widths.append(((2 * values[1] - values[0] - values[2]) / step ** 2) ** -0.5)
    assert np.median(widths) == pytest.approx(np.std(found), rel=0.12)


@pytest.mark.parametrize("channels", [2, 1])
def test_fit25_scores_its_first_lifetime(channels):
    """The one that a fit has chosen. With two channels it read the second lifetime as the
    background and the third as r0."""
    counts = np.random.default_rng(6).poisson(3000 * curves("fit25"))
    counts = counts if channels == 2 else counts.sum(axis=0, keepdims=True)
    problem = problem_of("fit25", counts)
    fit, start = fit_of("fit25", problem), MODELS["fit25"]
    chosen = list(fit.fit(start, held(6), problem).parameters)
    curve = np.array(problem.model)
    value = fit.lnprob(chosen, held(6), problem)
    np.testing.assert_allclose(problem.model, curve, rtol=1e-12)
    others = {tau: fit.lnprob([tau] + start[1:], held(6), problem) for tau in start[:4]}
    assert max(others, key=others.get) == chosen[0]
    assert others[chosen[0]] == pytest.approx(value, rel=1e-12)
    assert len(set(others.values())) == 4


def test_a_prior_is_added():
    counts = np.random.default_rng(4).poisson(3000 * curves("fit23"))
    problem = problem_of("fit23", counts)
    fit, x = fit_of("fit23", problem), [3.0, 0.0, R0, RHO]
    plain, normal, box = held(4, 0), held(4, 0), held(4, 0)
    normal.set_prior_json(0, '{"kind": "normal", "mu": 4.0, "sigma": 0.5}')
    box.set_prior_json(0, '{"kind": "uniform", "lb": 3.5, "ub": 4.5}')
    added = -0.5 * ((3.0 - 4.0) / 0.5) ** 2 - math.log(0.5 * math.sqrt(2 * math.pi))
    difference = fit.lnprob(x, normal, problem) - fit.lnprob(x, plain, problem)
    assert difference == pytest.approx(added, abs=1e-6)
    assert fit.lnprob(x, box, problem) == -math.inf


@pytest.mark.parametrize("name", ["fit23", "fit24", "fit25", "photonmle", PATTERNS])
def test_no_model_is_minus_infinity(name):
    """A lifetime that is no number: a sampler can compare -inf, not NaN."""
    problem = problem_of(name, np.random.default_rng(5).poisson(3000 * curves(name)))
    x = list(MODELS[name])
    x[0] = math.nan
    assert fit_of(name, problem).lnprob(x, held(len(x)), problem) == -math.inf


def test_the_registry_says_which_models_have_it():
    for name, entry in json.loads(tttrlib.registry_category_json("fit")).items():
        assert tttrlib.DecayFit2(name).supports_lnprob() == entry["supports_lnprob"], name
